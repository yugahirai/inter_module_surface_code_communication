import stim
from ._nz_surface import NZSurface
from ._surface_base import DIAGONALS, SurfaceBase


class Final_measurement(SurfaceBase):
    def make_head_circuit(self):
        self.head_circuit.append("TICK")
        self.append_mpp_round(self.head_circuit)
        self.append_logical_mpp(self.head_circuit)

    def get_pauli(self, qubit_index: int) -> str:
        return "Z" if (qubit_index in self.loc.x_ancillas) != self.switched else "X"

    def has_stabilizer(self, qubit_index: int) -> bool:
        if self.get_pauli(qubit_index) == "X":
            return not self.is_right_edge(qubit_index)
        return not self.is_bottom_edge(qubit_index)

    def append_mpp_round(self, circuit: stim.Circuit):
        for qubit_index in self.x_ancilla_list + self.z_ancilla_list:
            if not self.has_stabilizer(qubit_index):
                continue
            pauli = self.get_pauli(qubit_index)
            data = [self.get_data(qubit_index, dx, dy) for dx, dy in DIAGONALS]
            self.append_mpp_detector(
                circuit,
                pauli,
                [q for q in data if q is not None],
                self.get_last_round_recs(qubit_index, pauli),
            )
        for data in self.get_top_boundaries():
            self.append_mpp_detector(circuit, "X", data, [])
        for data in self.get_left_boundaries():
            self.append_mpp_detector(circuit, "Z", data, [])

    def get_top_boundaries(self):
        boundaries = []
        for patch in self.patches:
            left, right, top, bottom = self.qubits.bounds(patch)
            for x in range(left + 1, right, 2):
                if x % 4 == (top + 1 + 2 * self.switched) % 4:
                    pair = [(x - 1, top), (x + 1, top)]
                    boundaries.append([self.loc.get_qubit(*site) for site in pair])
        return boundaries

    def get_left_boundaries(self):
        boundaries = []
        for patch in self.patches:
            left, right, top, bottom = self.qubits.bounds(patch)
            for y in range(top + 1, bottom, 2):
                if y % 4 == (left + 3 + 2 * self.switched) % 4:
                    pair = [(left, y - 1), (left, y + 1)]
                    boundaries.append([self.loc.get_qubit(*site) for site in pair])
        return boundaries

    def get_last_round_recs(self, qubit_index: int, pauli: str):
        x, y = self.loc.get_location(qubit_index)
        left, right, top, bottom = self.get_bounds(qubit_index)
        target_rec = [self.get_rec(x, y, -1)]
        if pauli == "X" and y == bottom - 1:
            target_rec.append(self.get_rec(x, y + 2, -1))
        if pauli == "Z" and x == right - 1:
            target_rec.append(self.get_rec(x + 2, y, -1))
        return target_rec

    def append_mpp_detector(
        self, circuit: stim.Circuit, pauli: str, data: list[int], target_rec: list
    ):
        self.append_mpp(circuit, pauli, data)
        index = self.record.add_extra_record()
        if self.x_detector if pauli == "X" else self.z_detector:
            self.append_detector(circuit, [index] + target_rec)


class Final_measurement_nz(NZSurface):
    def make_head_circuit(self):
        self.head_circuit.append("TICK")
        self.append_mpp_round(self.head_circuit)
        self.append_check_detector(self.head_circuit, self.checks)
        self.append_logical_mpp(self.head_circuit)
