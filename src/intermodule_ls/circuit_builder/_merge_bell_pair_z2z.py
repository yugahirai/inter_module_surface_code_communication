import stim
from ._merge_lrc_z2z import Merge_lrc_z2z


class FeedbackSeam:
    # A seam whose link qubits are measured at the end of the round. byproducts
    # lists, for the round whose gates were appended last, each of these qubits
    # with the Pauli correction its outcome asks for.
    def initialize(self):
        super().initialize()
        self.byproducts: list[tuple[int, stim.PauliString]] = []

    def append_measurement(self, circuit: stim.Circuit, qubit_list: list[int]):
        self.append_feedback_measurement(circuit, self.byproducts)
        super().append_measurement(circuit, qubit_list)

    def append_reset(self, circuit: stim.Circuit):
        super().append_reset(circuit)
        self.append_gate(circuit, "R", [qubit for qubit, _ in self.byproducts])


class BellSeam(FeedbackSeam):
    # every CNOT across the seam is teleported through a Bell pair
    def append_first_reset(self, circuit: stim.Circuit):
        super().append_first_reset(circuit)
        bell_qubits = [q for pair in self.loc.bell_pairs.values() for q in pair]
        self.append_gate(circuit, "R", bell_qubits)

    def get_teleported_cnot(self, control: int, target: int):
        if self.get_module(control) == self.get_module(target):
            return None
        sender, receiver = self.loc.get_bell_pair(control, target)
        if self.get_module(control) == 1:
            sender, receiver = receiver, sender
        return control, target, sender, receiver

    def append_gate_layers(
        self,
        circuit: stim.Circuit,
        hadamard_before: list[int],
        layers: list[list[int]],
        hadamard_after: list[int],
    ):
        new_layers = [[] for _ in layers]
        teleported = [[] for _ in layers]
        for cycle, layer in enumerate(layers):
            for control, target in zip(layer[::2], layer[1::2]):
                gate = self.get_teleported_cnot(control, target)
                if gate is None:
                    new_layers[cycle] += [control, target]
                else:
                    teleported[cycle].append(gate)
        assert not teleported[0]
        for cycle, gates in enumerate(teleported):
            for control, target, sender, receiver in gates:
                new_layers[cycle] += [control, sender, receiver, target]
            # the pairs of the next layer are made during this one
            for _, _, sender, receiver in (teleported + [[]])[cycle + 1]:
                new_layers[cycle] += [sender, receiver]
        pairs = [gate for gates in teleported for gate in gates]
        super().append_gate_layers(
            circuit,
            hadamard_before + [sender for _, _, sender, _ in pairs],
            new_layers,
            hadamard_after + [receiver for _, _, _, receiver in pairs],
        )

        self.byproducts = []
        for cycle in range(len(layers)):
            rest = self.get_remaining_gates(layers[cycle + 1 :], hadamard_after)
            for control, target, sender, receiver in teleported[cycle]:
                self.byproducts.append((sender, self.propagate("X", target, rest)))
                self.byproducts.append((receiver, self.propagate("Z", control, rest)))


class Merge_bell_pair_z2z(BellSeam, Merge_lrc_z2z):
    pass
