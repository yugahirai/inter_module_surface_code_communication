import stim
from ._surface_base import XX_OBSERVABLE, SurfaceBase


class Merge_lrc_z2z(SurfaceBase):
    seam_gap = 4

    def make_head_circuit(self):
        self.set_patches([self.merged_patch])
        self.append_first_reset(self.head_circuit)
        self.add_first_zeros()
        self.append_round(self.head_circuit, True, self.append_first_detector)

    def make_body_circuit(self):
        self.append_merged_round(self.body_circuit, False)
        self.body_circuit.append("TICK")
        self.append_merged_round(self.body_circuit, True)

    def make_extra_round_circuit(self):
        self.switched = True
        self.append_merged_round(self.extra_circuit, False)

    def append_merged_round(self, circuit: stim.Circuit, even_round: bool):
        self.append_round(circuit, even_round, self.append_idling_detector)

    def make_tail_circuit(self):
        self.append_split_observable(self.tail_circuit)
        self.set_patches(self.separate_patches)
        self.tail_circuit.append("TICK")
        self.append_gate(
            self.tail_circuit, "R", self.x_ancilla_list + self.z_ancilla_list
        )
        self.append_syndrome_round(
            self.tail_circuit, self.switched, self.append_split_detector
        )

    def append_round(self, circuit: stim.Circuit, even_round: bool, append_detector):
        self.append_reset(circuit)
        self.append_syndrome_round(circuit, even_round, append_detector)

    def append_syndrome_round(
        self, circuit: stim.Circuit, even_round: bool, append_detector
    ):
        circuit.append("TICK")
        self.append_syndrome(circuit, even_round)
        append_detector(circuit)

    def add_first_zeros(self):
        t = self.record.t - 1
        for qubit_index in self.x_ancilla_list + self.z_ancilla_list:
            if qubit_index in self.x_ancilla_list:
                is_zero = not self.is_bottom_edge(qubit_index)
            else:
                is_zero = self.is_right_edge(qubit_index)
            if is_zero:
                x, y = self.loc.get_location(qubit_index)
                self.record.add_known_zero(x, y, t)

    def append_first_detector(self, circuit: stim.Circuit):
        first_x = [q for q in self.x_type_ancillas if not self.is_right_edge(q)]
        self.append_idling_detector(circuit, skip=set(first_x))

    def get_seam_x_ancillas(self):
        # the seam ancillas whose outcomes give XX; the one below the bottom row is
        # part of it in both kinds of rounds
        seam = self.get_column(self.x_ancilla_list + self.z_ancilla_list, self.seam)
        x_type = set(self.x_type_ancillas)
        return [q for q in seam if q in x_type or self.is_bottom_edge(q)]

    def append_split_observable(self, circuit: stim.Circuit):
        for qubit_index in self.get_seam_x_ancillas():
            x, y = self.loc.get_location(qubit_index)
            self.append_observable(circuit, self.get_rec(x, y, -1), XX_OBSERVABLE)

    def append_split_detector(self, circuit: stim.Circuit):
        seam_z = self.get_column(self.z_type_ancillas, self.seam)
        seam_x = self.get_column(self.x_type_ancillas, self.seam)
        right_z = [
            q
            for q in self.get_column(self.z_type_ancillas, self.seam + 2)
            if self.loc.get_location(q)[1] < self.get_bounds(q)[3]
        ]
        self.append_idling_detector(circuit, skip=set(seam_z + seam_x + right_z))
        if not self.z_detector:
            return
        for qubit_index in seam_z:
            x, y = self.loc.get_location(qubit_index)
            self.append_detector(
                circuit, [self.get_rec(x, y, -1), self.get_rec(x - 2, y, -2)]
            )
        for qubit_index in seam_x:
            x, y = self.loc.get_location(qubit_index)
            self.append_detector(
                circuit,
                [
                    self.get_rec(x, y, -1),
                    self.get_rec(x, y, -2),
                    self.get_rec(x + 2, y, -1),
                ],
            )
