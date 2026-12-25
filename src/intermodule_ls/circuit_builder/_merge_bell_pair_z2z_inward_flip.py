import stim
from ._merge_lrc_z2z import Merge_lrc_z2z
from ._qubits import MirroredQubits
from ._surface_base import XX_OBSERVABLE, ZZ_OBSERVABLE


class Merge_bell_pair_z2z_inward_flip(Merge_lrc_z2z):
    # Each patch keeps the lrc_z2z schedule of a separate patch. A seam row is a
    # pair of half-ancillas, one per module, that measures XX of the two data
    # qubits facing each other across the seam, every round. Rows alternate
    # between a Bell pair made before the data gates and a Bell measurement
    # after them, so every half-ancilla needs one data coupler and one link.
    seam_gap = 2
    qubits_class = MirroredQubits
    side = -1  # the half-ancillas are left (-1) or right (1) of their patch
    pair_layer, measurement_layer = 1, 2  # CNOT layers of the seam data gates
    linked = True

    def make_head_circuit(self):
        self.set_patches(self.separate_patches)
        self.seam_rows = self.get_seam_rows()
        self.append_first_reset(self.head_circuit)
        self.add_first_zeros()
        self.append_round(self.head_circuit, True, self.append_first_detector)

    def make_tail_circuit(self):
        self.append_split_observable(self.tail_circuit)
        self.linked = False
        self.tail_circuit.append("TICK")
        self.append_merged_round(self.tail_circuit, self.switched)

    def append_merged_round(self, circuit: stim.Circuit, even_round: bool):
        self.append_round(circuit, even_round, self.append_round_detector)

    def get_seam_rows(self):
        left_patch, right_patch = self.separate_patches
        top, bottom = self.qubits.top(left_patch), self.qubits.bottom(left_patch)
        columns = [self.get_seam_column(patch) for patch in self.separate_patches]
        return [
            (y, *[self.loc.get_qubit(x, y) for x in columns])
            for y in range(top + 1, bottom + 2, 2)
        ]

    def get_seam_column(self, patch) -> int:
        return self.qubits.seam_column(patch) + self.side

    def get_seam_halves(self):
        if not self.linked:
            return []
        return [half for _, *halves in self.seam_rows for half in halves]

    def get_seam_data(self, half: int):
        x, y = self.loc.get_location(half)
        return self.loc.get_qubit(x - self.side, y - 1)

    def is_pair_row(self, left_half: int, t: int) -> bool:
        return (left_half in self.loc.x_ancillas) != (t % 2 == 0)

    def is_xx_row(self, y: int) -> bool:
        # the row measures XX in every round
        return True

    def append_reset(self, circuit: stim.Circuit):
        super().append_reset(circuit)
        self.append_gate(circuit, "R", self.get_seam_halves())

    def append_measurement(self, circuit: stim.Circuit, qubit_list: list[int]):
        super().append_measurement(circuit, qubit_list + self.get_seam_halves())

    def append_gate_layers(
        self,
        circuit: stim.Circuit,
        hadamard_before: list[int],
        layers: list[list[int]],
        hadamard_after: list[int],
    ):
        hadamard_before, hadamard_after = list(hadamard_before), list(hadamard_after)
        layers = [list(layer) for layer in layers]
        pairs, measurements = [], []
        for y, left, right in self.seam_rows if self.linked else []:
            gates = [left, self.get_seam_data(left), right, self.get_seam_data(right)]
            if self.is_pair_row(left, self.record.t):
                hadamard_before += [left]
                pairs += [left, right]
                layers[self.pair_layer] += gates
                if self.is_xx_row(y):
                    hadamard_after += [left, right]
            else:
                if self.is_xx_row(y):
                    hadamard_before += [left, right]
                layers[self.measurement_layer] += gates
                measurements += [left, right]
                hadamard_after += [left]
        super().append_gate_layers(
            circuit, hadamard_before, layers, hadamard_after, pairs, measurements
        )

    def get_half_rec(self, half: int, t: int):
        x, y = self.loc.get_location(half)
        return self.record.get_record((x, y, t))

    def get_xx_recs(self, left: int, right: int, t: int):
        # records whose parity is the XX outcome of the row in round t
        halves = [left, right] if self.is_pair_row(left, t) else [left]
        return [self.get_half_rec(half, t) for half in halves]

    def get_first_column_z(self):
        ancillas = []
        for qubit_index in self.z_type_ancillas:
            x, y = self.loc.get_location(qubit_index)
            left, right, top, bottom = self.get_bounds(qubit_index)
            if x == left + 1 and y < bottom:
                ancillas.append(qubit_index)
        return ancillas

    def append_existing_detector(self, circuit: stim.Circuit, target_rec: list):
        self.append_detector(circuit, [r for r in target_rec if r is not None])

    def append_first_detector(self, circuit: stim.Circuit):
        first_x = [q for q in self.x_type_ancillas if not self.is_right_edge(q)]
        self.append_round_detector(circuit, skip=first_x, seam_x=False)

    def append_round_detector(self, circuit: stim.Circuit, skip=(), seam_x=True):
        t = self.record.t - 1
        self.append_idling_detector(
            circuit, skip=set(skip) | set(self.get_first_column_z())
        )
        if self.z_detector:
            self.append_seam_z_detector(circuit, t)
        if self.x_detector and self.linked and seam_x:
            self.append_seam_x_detector(circuit, t)
        if self.linked:
            self.append_byproduct_observable(circuit, t)

    def append_seam_z_detector(self, circuit: stim.Circuit, t: int):
        # The first-column Z checks of the two patches are only fixed together,
        # up to the Bell-measurement outcomes of this row and of the row below.
        bottom = self.qubits.bottom(self.separate_patches[0])
        right_half = {y: right for y, _, right in self.seam_rows}
        for y, left, right in self.seam_rows:
            if self.is_pair_row(left, t) or y >= bottom:
                continue
            target_rec = [
                self.record.get_record((self.qubits.left(patch) + 1, y, t))
                for patch in self.separate_patches
            ]
            target_rec.append(self.get_half_rec(right, t))
            target_rec.append(self.get_half_rec(right_half[y + 2], t - 1))
            self.append_existing_detector(circuit, target_rec)

    def append_seam_x_detector(self, circuit: stim.Circuit, t: int):
        # XX of a Bell-pair row and the row below it, against the previous round.
        rows = list(self.seam_rows)
        groups = []
        if not self.is_pair_row(rows[0][1], t):
            groups.append([rows.pop(0)])
        groups += [rows[i : i + 2] for i in range(0, len(rows), 2)]
        for group in groups:
            target_rec = []
            for _, left, right in group:
                target_rec += self.get_xx_recs(left, right, t)
                target_rec += self.get_xx_recs(left, right, t - 1)
            self.append_existing_detector(circuit, target_rec)

    def append_byproduct_observable(self, circuit: stim.Circuit, t: int):
        _, left, right = self.seam_rows[0]
        if not self.is_pair_row(left, t):
            self.append_observable(circuit, self.get_half_rec(right, t), ZZ_OBSERVABLE)

    def append_split_observable(self, circuit: stim.Circuit):
        t = self.record.t - 1
        for _, left, right in self.seam_rows:
            for target_rec in self.get_xx_recs(left, right, t):
                self.append_observable(circuit, target_rec, XX_OBSERVABLE)
