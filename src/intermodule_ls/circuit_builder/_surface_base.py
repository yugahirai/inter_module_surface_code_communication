import stim
from ._location import Location
from ._qubits import Qubits
from ._record import KNOWN_ZERO, Record

DIAGONALS = [(-1, -1), (-1, 1), (1, -1), (1, 1)]
ZZ_OBSERVABLE = 0
XX_OBSERVABLE = 1


class SurfaceBase:
    seam_gap = 0
    boundary_gap = 0
    bridge = False
    qubits_class = Qubits
    # True after an even number of merged rounds: every round exchanges the X and
    # the Z plaquettes, so the patches are left with the other tiling (the
    # boundaries keep their types)
    switched = False

    check_direction_x = [(-1, -1), (1, -1), (1, -1), (-1, -1)]
    check_direction_z = [(-1, -1), (-1, 1), (-1, 1), (-1, -1)]

    def __init__(
        self,
        location: Location,
        record: Record,
        qubits: Qubits,
        x_detector: bool = True,
        z_detector: bool = True,
    ):
        self.loc = location
        self.record = record
        self.qubits = qubits
        self.x_detector = x_detector
        self.z_detector = z_detector
        self.separate_patches = list(qubits.patches)
        self.merged_patch = tuple(qubits.patches)
        self.patches = list(qubits.patches)
        self.seam = qubits.right(self.separate_patches[0]) + 1
        self.head_circuit = stim.Circuit()
        self.body_circuit = stim.Circuit()
        self.extra_circuit = stim.Circuit()
        self.tail_circuit = stim.Circuit()
        self.z_type_ancillas: list[int] = []
        self.x_type_ancillas: list[int] = []

    def build(self, body: bool = True, extra_round: bool = False):
        # Head: 1 merged round. Body: 2 merged rounds, repeated. Extra: 1 more
        # merged round, for an even total. Only what is used is built, so every
        # detector looks back at rounds that are really in the circuit.
        self.initialize()
        self.make_head_circuit()
        if body:
            self.make_body_circuit()
        if extra_round:
            self.make_extra_round_circuit()
        self.make_tail_circuit()

    def make_body_circuit(self):
        pass

    def make_tail_circuit(self):
        pass

    def initialize(self):
        self.patch_of: dict[int, int] = {}
        self.data_list = self.select_in_patches(
            sorted(self.loc.data_qubits), self.is_data_in_patch
        )
        self.x_ancilla_list = self.select_in_patches(
            self.loc.x_ancillas, self.is_ancilla_in_patch
        )
        self.z_ancilla_list = self.select_in_patches(
            self.loc.z_ancillas, self.is_ancilla_in_patch
        )

    def set_patches(self, patches):
        self.patches = list(patches)
        self.initialize()

    def select_in_patches(self, qubit_list, is_in_patch) -> list[int]:
        selected = []
        for qubit_index in qubit_list:
            for patch in self.patches:
                if is_in_patch(qubit_index, patch):
                    self.patch_of[qubit_index] = patch
                    selected.append(qubit_index)
                    break
        return selected

    def is_data_in_patch(self, qubit_index: int, patch):
        x, y = self.loc.get_location(qubit_index)
        left, right, top, bottom = self.qubits.bounds(patch)
        return left <= x <= right and top <= y <= bottom

    def is_ancilla_in_patch(self, qubit_index: int, patch):
        x, y = self.loc.get_location(qubit_index)
        left, right, top, bottom = self.qubits.bounds(patch)
        return (
            left <= x <= right + 1
            and top <= y <= bottom + 1
            and not (x == right + 1 and y == bottom + 1)
        )

    def get_bounds(self, qubit_index: int):
        return self.qubits.bounds(self.patch_of[qubit_index])

    def is_right_edge(self, qubit_index: int) -> bool:
        x, y = self.loc.get_location(qubit_index)
        return x == self.get_bounds(qubit_index)[1] + 1

    def is_bottom_edge(self, qubit_index: int) -> bool:
        x, y = self.loc.get_location(qubit_index)
        return y == self.get_bounds(qubit_index)[3] + 1

    def get_module(self, qubit_index: int) -> int:
        x, y = self.loc.get_position(qubit_index)
        return self.qubits.module(x)

    def get_data(self, qubit_index: int, dx: int, dy: int):
        x, y = self.loc.get_location(qubit_index)
        target = self.loc.get_qubit(x + dx, y + dy)
        if target in self.loc.data_qubits:
            if self.patch_of.get(target) == self.patch_of[qubit_index]:
                return target
        return None

    def get_column(self, qubit_list: list[int], x: int):
        return [q for q in qubit_list if self.loc.get_location(q)[0] == x]

    @staticmethod
    def append_gate(circuit: stim.Circuit, name: str, targets: list[int]):
        if targets:
            circuit.append(name, targets)

    def append_mpp(self, circuit: stim.Circuit, pauli: str, qubit_list: list[int]):
        targets = []
        for qubit_index in qubit_list:
            targets.append(stim.target_pauli(qubit_index, pauli))
            targets.append(stim.target_combiner())
        circuit.append("MPP", targets[:-1])

    def get_logical_z(self):
        top = self.qubits.top(self.patches[0])
        return [q for q in self.data_list if self.loc.get_location(q)[1] == top]

    def get_logical_xx(self):
        columns = [self.qubits.seam_column(patch) for patch in self.patches]
        return [q for q in self.data_list if self.loc.get_location(q)[0] in columns]

    def append_logical_mpp(self, circuit: stim.Circuit):
        for pauli, data, log_number in (
            ("Z", self.get_logical_z(), ZZ_OBSERVABLE),
            ("X", self.get_logical_xx(), XX_OBSERVABLE),
        ):
            self.append_mpp(circuit, pauli, data)
            index = self.record.add_extra_record()
            self.append_observable(circuit, index, log_number)

    def append_first_reset(self, circuit: stim.Circuit):
        self.append_gate(circuit, "R", self.data_list)

    def append_reset(self, circuit: stim.Circuit):
        self.append_gate(circuit, "R", self.x_ancilla_list + self.z_ancilla_list)

    def append_measurement(self, circuit: stim.Circuit, qubit_list: list[int]):
        for qubit_index in qubit_list:
            x, y = self.loc.get_location(qubit_index)
            self.record.add_record(x, y, self.record.t)
        self.append_gate(circuit, "M", qubit_list)

    def append_syndrome(self, circuit: stim.Circuit, even_round: bool):
        if even_round:
            z_first, x_first = self.x_ancilla_list, self.z_ancilla_list
        else:
            z_first, x_first = self.z_ancilla_list, self.x_ancilla_list
        self.append_syndrome_gates(circuit, list(z_first), list(x_first))
        self.append_measurement(circuit, self.x_ancilla_list + self.z_ancilla_list)
        self.record.t += 1

    def append_syndrome_gates(
        self, circuit: stim.Circuit, z_first: list[int], x_first: list[int]
    ):
        hadamard_before = self.get_hadamard_targets(z_first, x_first)
        layers = [
            self.get_cnot_targets(z_first, x_first, 0),
            self.get_cnot_targets(z_first, x_first, 1),
            self.get_cnot_targets(x_first, z_first, 2),
            self.get_cnot_targets(x_first, z_first, 3),
        ]
        hadamard_after = self.get_hadamard_targets(x_first, z_first)
        self.z_type_ancillas, self.x_type_ancillas = x_first, z_first
        self.append_gate_layers(circuit, hadamard_before, layers, hadamard_after)

    def append_gate_layers(
        self,
        circuit: stim.Circuit,
        hadamard_before: list[int],
        layers: list[list[int]],
        hadamard_after: list[int],
        pairs: list[int] = (),
        measurements: list[int] = (),
    ):
        # pairs, measurements: the CNOTs of the Bell pairs and of the Bell
        # measurements across the seam, in a layer of their own before and after
        # the four layers of the round
        self.append_gate(circuit, "H", hadamard_before)
        circuit.append("TICK")
        if pairs:
            self.append_cnot_layer(circuit, pairs)
        for layer in layers:
            self.append_cnot_layer(circuit, layer)
        if measurements:
            self.append_cnot_layer(circuit, measurements)
        self.append_gate(circuit, "H", hadamard_after)
        circuit.append("TICK")

    def append_cnot_layer(self, circuit: stim.Circuit, targets: list[int]):
        self.append_gate(circuit, "CNOT", targets)
        circuit.append("TICK")

    def get_hadamard_targets(
        self, z_type_ancillas: list[int], x_type_ancillas: list[int]
    ):
        return [q for q in x_type_ancillas if not self.is_right_edge(q)] + [
            q for q in z_type_ancillas if self.is_bottom_edge(q)
        ]

    def get_cnot_targets(
        self, z_type_ancillas: list[int], x_type_ancillas: list[int], cycle: int
    ):
        targets = []
        dx, dy = self.check_direction_z[cycle]
        for qubit_index in z_type_ancillas:
            if self.is_bottom_edge(qubit_index):
                continue
            data = self.get_data(qubit_index, dx, dy)
            if data is not None:
                targets += [data, qubit_index]
        dx, dy = self.check_direction_x[cycle]
        for qubit_index in x_type_ancillas:
            if self.is_right_edge(qubit_index):
                continue
            data = self.get_data(qubit_index, dx, dy)
            if data is not None:
                targets += [qubit_index, data]
        return targets

    def get_remaining_gates(self, layers: list[list[int]], hadamard_after: list[int]):
        rest = stim.Circuit()
        for layer in layers:
            self.append_gate(rest, "CNOT", layer)
        self.append_gate(rest, "H", hadamard_after)
        return rest

    def propagate(self, pauli: str, qubit_index: int, rest: stim.Circuit):
        byproduct = stim.PauliString(self.loc.num_qubits)
        byproduct[qubit_index] = pauli
        return byproduct.after(rest)

    def append_feedback_measurement(self, circuit: stim.Circuit, byproducts: list):
        # byproducts: (measured qubit, Pauli correction to apply if it gives 1)
        self.append_gate(circuit, "M", [qubit for qubit, _ in byproducts])
        records = [self.record.add_extra_record() for _ in byproducts]
        for record, (_, byproduct) in zip(records, byproducts):
            outcome = stim.target_rec(record - len(self.record))
            for qubit_index in byproduct.pauli_indices("XY"):
                circuit.append("CX", [outcome, qubit_index])
            for qubit_index in byproduct.pauli_indices("YZ"):
                if qubit_index in self.loc.data_qubits:
                    circuit.append("CZ", [outcome, qubit_index])

    def get_rec(self, x: int, y: int, time_step: int):
        return self.record.get_record((x, y, self.record.t + time_step))

    def append_detector(self, circuit: stim.Circuit, target_rec: list):
        if any(r is None for r in target_rec):
            return
        offset = len(self.record)
        circuit.append(
            "DETECTOR",
            [stim.target_rec(r - offset) for r in target_rec if r != KNOWN_ZERO],
        )

    def append_observable(
        self, circuit: stim.Circuit, target_rec: int, log_number: int
    ):
        circuit.append(
            "OBSERVABLE_INCLUDE",
            [stim.target_rec(target_rec - len(self.record))],
            log_number,
        )

    def append_idling_detector(self, circuit: stim.Circuit, skip=()):
        z_type = [q for q in self.z_type_ancillas if q not in skip]
        x_type = [q for q in self.x_type_ancillas if q not in skip]
        if self.z_detector:
            self.append_z_idling_detector(circuit, z_type, x_type)
        if self.x_detector:
            self.append_x_idling_detector(circuit, z_type, x_type)

    def append_z_idling_detector(
        self, circuit: stim.Circuit, z_type: list[int], x_type: list[int]
    ):
        for qubit_index in z_type:
            x, y = self.loc.get_location(qubit_index)
            left, right, top, bottom = self.get_bounds(qubit_index)
            if y >= bottom:
                continue
            target_rec = [self.get_rec(x, y, -1)]
            if x == right + 1:
                target_rec += [self.get_rec(x, y, -2), self.get_rec(x - 2, y, -2)]
            elif x != left + 1:
                target_rec += [self.get_rec(x - 2, y, -2)]
            self.append_detector(circuit, target_rec)
        for qubit_index in x_type:
            if self.is_right_edge(qubit_index):
                x, y = self.loc.get_location(qubit_index)
                self.append_detector(
                    circuit, [self.get_rec(x, y, -1), self.get_rec(x, y, -2)]
                )

    def append_x_idling_detector(
        self, circuit: stim.Circuit, z_type: list[int], x_type: list[int]
    ):
        for qubit_index in x_type:
            if self.is_right_edge(qubit_index):
                continue
            x, y = self.loc.get_location(qubit_index)
            left, right, top, bottom = self.get_bounds(qubit_index)
            target_rec = [self.get_rec(x, y, -1)]
            if y == bottom + 1:
                target_rec += [self.get_rec(x, y, -2), self.get_rec(x, y - 2, -2)]
            elif y != top + 1:
                target_rec += [self.get_rec(x, y - 2, -2)]
            self.append_detector(circuit, target_rec)
        for qubit_index in z_type:
            if self.is_bottom_edge(qubit_index):
                x, y = self.loc.get_location(qubit_index)
                self.append_detector(
                    circuit, [self.get_rec(x, y, -1), self.get_rec(x, y, -2)]
                )
