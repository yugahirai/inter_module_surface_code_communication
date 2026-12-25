import stim
from ._merge_bell_pair_z2z import FeedbackSeam
from ._merge_lrc_z2z import Merge_lrc_z2z


class PairMeasurementSeam(FeedbackSeam):
    # Every seam ancilla has a partner in the other module, which takes over its
    # CNOT across the seam. The two are joined by a Bell pair before the round or
    # by a Bell measurement after it, whichever the order of their gates allows.
    def append_first_reset(self, circuit: stim.Circuit):
        super().append_first_reset(circuit)
        self.append_gate(circuit, "R", list(self.loc.seam_partners.values()))

    def get_seam_gates(self, layers: list[list[int]]):
        gates = []
        for cycle, layer in enumerate(layers):
            for control, target in zip(layer[::2], layer[1::2]):
                if self.get_module(control) != self.get_module(target):
                    gates.append((cycle, control, target))
        return gates

    def append_gate_layers(
        self,
        circuit: stim.Circuit,
        hadamard_before: list[int],
        layers: list[list[int]],
        hadamard_after: list[int],
    ):
        seam_gates = self.get_seam_gates(layers)
        new_layers = [list(layer) for layer in layers]
        pairs, measurements = [], []
        for cycle, ancilla, data in seam_gates:
            partner = self.loc.seam_partners[ancilla]
            layer = new_layers[cycle]
            gates = list(zip(layer[::2], layer[1::2]))
            layer[2 * gates.index((ancilla, data))] = partner
            if cycle < len(layers) // 2:
                assert ancilla in hadamard_before
                assert not self.is_target(ancilla, layers[:cycle])
                pairs += [ancilla, partner]
            else:
                assert ancilla in hadamard_after
                assert not self.is_target(ancilla, layers[cycle + 1 :])
                measurements += [ancilla, partner]

        super().append_gate_layers(
            circuit,
            hadamard_before + measurements[1::2],
            new_layers,
            hadamard_after + pairs[1::2],
            pairs,
            measurements,
        )

        self.byproducts = []
        for cycle, ancilla, data in seam_gates:
            if ancilla in pairs:
                pauli, qubit, remaining = "Z", ancilla, new_layers
            else:
                pauli, qubit, remaining = "X", data, new_layers[cycle + 1 :]
            rest = self.get_remaining_gates(remaining + [measurements], hadamard_after)
            byproduct = self.propagate(pauli, qubit, rest)
            assert not any(byproduct[q] for q in self.loc.seam_partners.values())
            self.byproducts.append((self.loc.seam_partners[ancilla], byproduct))

    @staticmethod
    def is_target(qubit: int, layers: list[list[int]]) -> bool:
        return any(qubit in layer[1::2] for layer in layers)


class Merge_bell_pair_meas(PairMeasurementSeam, Merge_lrc_z2z):
    pass
