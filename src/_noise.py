"""Circuit-level noise for the circuits of both code families."""

import collections

import stim

ANNOTATIONS = ("QUBIT_COORDS", "SHIFT_COORDS", "DETECTOR", "OBSERVABLE_INCLUDE")
NOISELESS = ANNOTATIONS + ("MPP", "TICK")
# <name>_modular: the two-qubit noise of the gates across two modules is N times larger
MODULAR_SUFFIX = "_modular"


def si1000(p: float) -> dict:
    return dict(
        reset=2 * p,
        measure=5 * p,
        after_measure=p,
        one_qubit=p / 10,
        two_qubit=p,
        idle=p / 10,
        idle_during_reset_or_measure=2 * p,
    )


def uniform_depolarizing(p: float) -> dict:
    return dict(
        reset=p,
        measure=p,
        after_measure=p,
        one_qubit=p,
        two_qubit=p,
        idle=p,
        idle_during_reset_or_measure=0,
    )


RATES = {"SI1000": si1000, "uniform_depolarizing": uniform_depolarizing}
NOISE_MODELS = [*RATES, *(name + MODULAR_SUFFIX for name in RATES)]


def noisy_moment(moment, rates, modules, n_qubits, N, free_links) -> stim.Circuit:
    # moment: the instructions between two TICKs
    noisy = stim.Circuit()
    after = collections.defaultdict(list)  # (noise, rate, across modules) -> qubits
    used, collapsed, link_only = [], False, True
    for inst in moment:
        if inst.name in ANNOTATIONS:
            noisy.append(inst)
            continue
        gate = stim.gate_data(inst.name)
        qubits = [target.value for target in inst.targets_copy()]
        used += qubits
        if inst.name == "M":
            noisy.append("M", qubits, rates["measure"])
            after["DEPOLARIZE1", rates["after_measure"]] += qubits
        elif inst.name == "R":
            noisy.append(inst)
            after["X_ERROR", rates["reset"]] += qubits
        elif gate.is_unitary and gate.is_single_qubit_gate:
            noisy.append(inst)
            after["DEPOLARIZE1", rates["one_qubit"]] += qubits
        elif gate.is_unitary and gate.is_two_qubit_gate:
            noisy.append(inst)
            for a, b in zip(qubits[::2], qubits[1::2]):
                across = modules[a] != modules[b]
                link_only &= across
                key = "DEPOLARIZE2", rates["two_qubit"], across and N is not None
                after[key] += [a, b]
            continue
        else:
            raise ValueError(f"no noise is defined for {inst}")
        collapsed |= inst.name in ("M", "R")
        link_only = False
    for name, rate, *across in sorted(after):
        targets = after[name, rate, *across]
        noisy.append(name, targets, N * rate if across == [True] else rate)

    if len(set(used)) != len(used):
        raise ValueError(f"a qubit is used twice without a TICK in between:\n{noisy}")
    idle = sorted(set(range(n_qubits)) - set(used))
    # a layer without gates has no noise, and neither have the qubits that wait
    # during a layer of links between modules if these have a layer of their own
    if used and idle and rates["idle"] and not (free_links and link_only):
        noisy.append("DEPOLARIZE1", idle, rates["idle"])
        if collapsed and rates["idle_during_reset_or_measure"]:
            noisy.append("DEPOLARIZE1", idle, rates["idle_during_reset_or_measure"])
    return noisy


def noisy_block(circuit: stim.Circuit, *args) -> stim.Circuit:
    noisy, moment = stim.Circuit(), []
    for inst in circuit:
        if isinstance(inst, stim.CircuitRepeatBlock):
            noisy += noisy_moment(moment, *args)
            body = noisy_block(inst.body_copy(), *args)
            noisy.append(stim.CircuitRepeatBlock(inst.repeat_count, body))
            moment = []
        elif inst.name == "TICK":
            noisy += noisy_moment(moment, *args)
            noisy.append("TICK")
            moment = []
        else:
            moment.append(inst)
    return noisy + noisy_moment(moment, *args)


def add_noise(
    circuit: stim.Circuit,
    noise_model: str,
    p: float,
    modules: dict[int, int],
    N: float = 1.0,
    free_links: bool = False,
) -> stim.Circuit:
    # modules: qubit -> the module it is in
    # free_links: the other qubits do not idle during a layer of links between modules
    rates = RATES[noise_model.removesuffix(MODULAR_SUFFIX)](p)
    if not noise_model.endswith(MODULAR_SUFFIX):
        N = None
    # the noise starts at the first gate and ends at the last one
    gates = [i for i, inst in enumerate(circuit) if inst.name not in NOISELESS]
    start, end = gates[0], gates[-1] + 1
    noisy = noisy_block(
        circuit[start:end], rates, modules, circuit.num_qubits, N, free_links
    )
    return circuit[:start] + noisy + circuit[end:]
