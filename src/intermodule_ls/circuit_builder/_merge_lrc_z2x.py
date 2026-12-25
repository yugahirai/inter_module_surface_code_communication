import stim
from ._surface_base import XX_OBSERVABLE, ZZ_OBSERVABLE
from ._merge_lrc_z2z import Merge_lrc_z2z


class Merge_lrc_z2x(Merge_lrc_z2z):
    z2x_check_direction_x = [(-1, -1), (-1, 1), (-1, 1), (-1, -1)]
    z2x_check_direction_z = [(-1, -1), (1, -1), (1, -1), (-1, -1)]

    def make_head_circuit(self):
        self.set_patches([self.merged_patch])
        self.left, self.right, self.top, self.bottom = self.qubits.bounds(
            self.merged_patch
        )
        self.z2x_ancilla_list = self.make_z2x_ancilla_list()
        self.append_first_reset(self.head_circuit)
        self.append_merged_round(self.head_circuit, True, first_round=True)

    def has_data(self, x: int, y: int):
        return self.left <= x <= self.right and self.top <= y <= self.bottom

    def make_z2x_ancilla_list(self):
        neighbors = set(self.z2x_check_direction_x + self.z2x_check_direction_z)
        ancillas = []
        for x in range(self.left - 1, self.right + 2, 2):
            for y in range(self.top - 1, self.bottom + 2, 2):
                if any(self.has_data(x + dx, y + dy) for dx, dy in neighbors):
                    ancillas.append(self.loc.get_qubit(x, y))
        return ancillas

    def is_x2z(self, qubit_index: int, even_round: bool):
        x, y = self.loc.get_location(qubit_index)
        return (x % 4 == (y + 2) % 4) == even_round

    def append_merged_round(
        self, circuit: stim.Circuit, even_round: bool, first_round: bool = False
    ):
        hadamard_before = []
        hadamard_after = []
        cnot_layers = [[] for _ in range(4)]
        self.z_type_ancillas = []
        self.x_type_ancillas = []
        for ancilla in self.z2x_ancilla_list:
            x, y = self.loc.get_location(ancilla)
            x2z = self.is_x2z(ancilla, even_round)
            left_column = x == self.left - 1
            top_row = y == self.top - 1
            if x2z:
                self.z_type_ancillas.append(ancilla)
                if not left_column:
                    hadamard_before.append(ancilla)
                if top_row:
                    hadamard_after.append(ancilla)
            else:
                self.x_type_ancillas.append(ancilla)
                if top_row:
                    hadamard_before.append(ancilla)
                if not left_column:
                    hadamard_after.append(ancilla)
            for cycle in range(4):
                is_control = (cycle < 2) == x2z
                if is_control:
                    dx, dy = self.z2x_check_direction_x[cycle]
                else:
                    dx, dy = self.z2x_check_direction_z[cycle]
                if not self.has_data(x + dx, y + dy):
                    continue
                data = self.loc.get_qubit(x + dx, y + dy)
                cnot_layers[cycle] += [ancilla, data] if is_control else [data, ancilla]

        self.append_gate(circuit, "R", self.z2x_ancilla_list)
        circuit.append("TICK")
        self.append_gate_layers(circuit, hadamard_before, cnot_layers, hadamard_after)
        self.append_measurement(circuit, self.z2x_ancilla_list)
        self.record.t += 1
        self.append_z2x_detector(circuit, first_round)
        self.append_zz_observable(circuit)

    def append_z2x_detector(self, circuit: stim.Circuit, first_round: bool):
        if self.x_detector and not first_round:
            for qubit_index in self.x_type_ancillas:
                x, y = self.loc.get_location(qubit_index)
                if x <= self.left + 1:
                    continue
                if y == self.top - 1:
                    previous = [
                        self.get_rec(x - 2, y, -1),
                        self.get_rec(x - 2, y, -2),
                        self.get_rec(x, y, -2),
                    ]
                else:
                    previous = [self.get_rec(x - 2, y, -2)]
                self.append_detector(circuit, [self.get_rec(x, y, -1)] + previous)

        if self.z_detector:
            for qubit_index in self.z_type_ancillas:
                x, y = self.loc.get_location(qubit_index)
                if y <= self.top + 1:
                    continue
                left_column = x == self.left - 1
                if first_round:
                    previous = [self.get_rec(x, y - 2, -1)] if left_column else []
                elif left_column:
                    previous = [
                        self.get_rec(x, y - 2, -1),
                        self.get_rec(x, y - 2, -2),
                        self.get_rec(x, y, -2),
                    ]
                else:
                    previous = [self.get_rec(x, y - 2, -2)]
                self.append_detector(circuit, [self.get_rec(x, y, -1)] + previous)

    def append_zz_observable(self, circuit: stim.Circuit):
        for qubit_index in self.z2x_ancilla_list:
            x, y = self.loc.get_location(qubit_index)
            if y != self.top + 1:
                continue
            if x == self.left - 1 or qubit_index in self.z_type_ancillas:
                self.append_observable(circuit, self.get_rec(x, y, -1), ZZ_OBSERVABLE)

    def append_split_observable(self, circuit: stim.Circuit):
        for qubit_index in self.get_column(self.x_type_ancillas, self.seam):
            x, y = self.loc.get_location(qubit_index)
            self.append_observable(circuit, self.get_rec(x, y, -1), XX_OBSERVABLE)
            if y == self.top - 1:
                self.append_observable(
                    circuit, self.get_rec(self.seam + 2, y, -1), XX_OBSERVABLE
                )

    def append_split_detector(self, circuit: stim.Circuit):
        if self.z_detector:
            for qubit_index in self.z_type_ancillas:
                x, y = self.loc.get_location(qubit_index)
                left, right, top, bottom = self.get_bounds(qubit_index)
                if y >= bottom or x == self.seam + 2:
                    continue
                target_rec = [self.get_rec(x, y, -1), self.get_rec(x - 2, y, -2)]
                if x == left + 1:
                    target_rec.append(self.get_rec(x - 2, y + 2, -2))
                self.append_detector(circuit, target_rec)

            for qubit_index in self.x_type_ancillas:
                if not self.is_right_edge(qubit_index):
                    continue
                x, y = self.loc.get_location(qubit_index)
                target_rec = [self.get_rec(x, y, -1), self.get_rec(x, y, -2)]
                if x == self.seam:
                    target_rec.append(self.get_rec(x + 2, y, -1))
                self.append_detector(circuit, target_rec)

        if self.x_detector:
            for qubit_index in self.x_type_ancillas:
                if self.is_right_edge(qubit_index):
                    continue
                x, y = self.loc.get_location(qubit_index)
                left, right, top, bottom = self.get_bounds(qubit_index)
                target_rec = [self.get_rec(x, y, -1), self.get_rec(x, y - 2, -2)]
                if y == top + 1:
                    target_rec.append(self.get_rec(x + 2, y - 2, -2))
                self.append_detector(circuit, target_rec)

            for qubit_index in self.z_type_ancillas:
                if self.is_bottom_edge(qubit_index):
                    x, y = self.loc.get_location(qubit_index)
                    self.append_detector(
                        circuit, [self.get_rec(x, y, -1), self.get_rec(x, y, -2)]
                    )
