import math

import numpy as np
import stim
from sinter import CompiledDecoder, Decoder


class InMemoryDecoder(Decoder):
    def decode_via_files(
        self,
        *,
        num_shots,
        num_dets,
        num_obs,
        dem_path,
        dets_b8_in_path,
        obs_predictions_b8_out_path,
        tmp_dir,
    ):
        dem = stim.DetectorErrorModel.from_file(dem_path)
        compiled = self.compile_decoder_for_dem(dem=dem)
        dets = np.fromfile(dets_b8_in_path, dtype=np.uint8)
        dets = dets.reshape(num_shots, math.ceil(num_dets / 8))
        predictions = compiled.decode_shots_bit_packed(
            bit_packed_detection_event_data=dets
        )
        predictions.tofile(obs_predictions_b8_out_path)


class PyMatchingCorrelatedCompiledDecoder(CompiledDecoder):
    def __init__(self, matcher, num_observables, num_passes=2):
        self.matcher = matcher
        self.num_obs_bytes = math.ceil(num_observables / 8)
        self.passes = {} if num_passes == 2 else {"num_passes": num_passes}

    def decode_shots_bit_packed(self, *, bit_packed_detection_event_data):
        predictions = self.matcher.decode_batch(
            bit_packed_detection_event_data,
            bit_packed_shots=True,
            bit_packed_predictions=True,
            enable_correlations=True,
            **self.passes,
        )
        predictions = np.asarray(predictions, dtype=np.uint8)
        if predictions.ndim == 1:
            predictions = predictions[:, np.newaxis]
        missing = self.num_obs_bytes - predictions.shape[1]
        if missing > 0:
            pad = np.zeros((predictions.shape[0], missing), dtype=np.uint8)
            predictions = np.concatenate([predictions, pad], axis=1)
        return predictions[:, : self.num_obs_bytes]


class PyMatchingCorrelatedDecoder(InMemoryDecoder):
    def __init__(self, num_passes=2):
        self.num_passes = num_passes

    def compile_decoder_for_dem(self, *, dem):
        import pymatching

        matcher = pymatching.Matching.from_detector_error_model(
            dem, enable_correlations=True
        )
        return PyMatchingCorrelatedCompiledDecoder(
            matcher, dem.num_observables, self.num_passes
        )


class BeliefMatchingCompiledDecoder(CompiledDecoder):
    def __init__(self, decoder, num_detectors):
        self.decoder = decoder
        self.num_detectors = num_detectors

    def decode_shots_bit_packed(self, *, bit_packed_detection_event_data):
        shots = np.unpackbits(
            bit_packed_detection_event_data,
            axis=1,
            bitorder="little",
            count=self.num_detectors,
        )
        predictions = self.decoder.decode_batch(shots)
        return np.packbits(predictions, axis=1, bitorder="little")


class BeliefMatchingDecoder(InMemoryDecoder):
    def __init__(self, max_bp_iters=20, bp_method="product_sum"):
        self.max_bp_iters, self.bp_method = max_bp_iters, bp_method

    def compile_decoder_for_dem(self, *, dem):
        from beliefmatching import BeliefMatching

        decoder = BeliefMatching.from_detector_error_model(
            dem, max_bp_iters=self.max_bp_iters, bp_method=self.bp_method
        )
        return BeliefMatchingCompiledDecoder(decoder, dem.num_detectors)


def perturbed_dem(dem, sigma, seed):
    rng = np.random.default_rng(seed)
    out = stim.DetectorErrorModel()
    for instruction in dem.flattened():
        if instruction.type == "error":
            factor = math.exp(sigma * rng.standard_normal())
            p = min(0.4, instruction.args_copy()[0] * factor)
            instruction = stim.DemInstruction("error", [p], instruction.targets_copy())
        out.append(instruction)
    return out


def xor_probability(p, q):
    return p * (1 - q) + q * (1 - p)


def log_odds(p):
    return math.log((1 - p) / p)


class EdgeSetWeight:
    def __init__(self, dem):
        marginal, joint = {}, {}
        for instruction in dem.flattened():
            if instruction.type != "error":
                continue
            p = instruction.args_copy()[0]
            edges = self.edges_of(instruction)
            for e in edges:
                marginal[e] = xor_probability(marginal.get(e, 0.0), p)
            for a in edges:
                for b in edges:
                    if a != b:
                        joint[a, b] = xor_probability(joint.get((a, b), 0.0), p)
        self.alone = {e: log_odds(p) for e, p in marginal.items()}
        self.given = {e: {} for e in marginal}
        for (first, second), p in joint.items():
            conditional = log_odds(min(0.5, p / marginal[first]))
            if conditional < self.alone[second]:
                self.given[first][second] = conditional

    def edges_of(self, instruction):
        parts = [[]]
        for target in instruction.targets_copy():
            if target.is_separator():
                parts.append([])
            elif target.is_relative_detector_id():
                parts[-1].append(target.val)
        return [
            self.key(*part, -1) if len(part) == 1 else self.key(*part)
            for part in parts
            if part
        ]

    @staticmethod
    def key(u, v):
        return (u, v) if u < v else (v, u)

    def __call__(self, edges):
        total, discounted, charged = 0.0, {}, set()
        for edge in sorted(self.key(int(u), int(v)) for u, v in edges):
            total += min(self.alone[edge], discounted.get(edge, math.inf))
            charged.add(edge)
            for partner, conditional in self.given[edge].items():
                if partner in charged:
                    continue
                if conditional < discounted.get(partner, math.inf):
                    discounted[partner] = conditional
        return total


class EnsembleCompiledDecoder(CompiledDecoder):
    def __init__(self, members, weight, num_detectors):
        self.members, self.weight = members, weight
        self.num_detectors = num_detectors

    def correction_weight(self, member, syndrome):
        edges = member.matcher.decode_to_edges_array(
            syndrome, enable_correlations=True, **member.passes
        )
        return self.weight(edges)

    def decode_shots_bit_packed(self, *, bit_packed_detection_event_data):
        shots = bit_packed_detection_event_data
        predictions = np.stack(
            [
                member.decode_shots_bit_packed(bit_packed_detection_event_data=shots)
                for member in self.members
            ]
        )
        result = predictions[0].copy()
        disputed = np.flatnonzero((predictions != predictions[0]).any(axis=(0, 2)))
        for shot in disputed:
            syndrome = np.unpackbits(
                shots[shot], bitorder="little", count=self.num_detectors
            )
            weights = [self.correction_weight(m, syndrome) for m in self.members]
            result[shot] = predictions[int(np.argmin(weights)), shot]
        return result


class EnsembleDecoder(InMemoryDecoder):
    def __init__(self, size=11, sigma=1.0, num_passes=4):
        self.size, self.sigma, self.num_passes = size, sigma, num_passes

    def compile_decoder_for_dem(self, *, dem):
        member = PyMatchingCorrelatedDecoder(self.num_passes)
        dems = [dem]
        dems += [perturbed_dem(dem, self.sigma, seed) for seed in range(1, self.size)]
        members = [member.compile_decoder_for_dem(dem=d) for d in dems]
        return EnsembleCompiledDecoder(members, EdgeSetWeight(dem), dem.num_detectors)


# short names accepted by --decoder of run_sinter.py
DECODER_ALIASES = {
    "pymatching_2pass": "pymatching_correlated",
    "pymatching_3pass": "pymatching_correlated_3pass",
    "pymatching_4pass": "pymatching_correlated_4pass",
}
CUSTOM_DECODERS = {
    "pymatching_correlated": PyMatchingCorrelatedDecoder(),
    "pymatching_correlated_3pass": PyMatchingCorrelatedDecoder(num_passes=3),
    "pymatching_correlated_4pass": PyMatchingCorrelatedDecoder(num_passes=4),
    "beliefmatching": BeliefMatchingDecoder(),
    "pymatching_ensemble": EnsembleDecoder(size=11),
    "pymatching_ensemble_21": EnsembleDecoder(size=21),
    "pymatching_ensemble_2pass": EnsembleDecoder(size=11, num_passes=2),
}
