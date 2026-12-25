import stim
from ._merge_bell_pair_z2z_inward_flip import Merge_bell_pair_z2z_inward_flip
from ._qubits import RightMirroredQubits
from ._surface_base import XX_OBSERVABLE


class Merge_bell_pair_z2z_outward_flip(Merge_bell_pair_z2z_inward_flip):
    # Each patch keeps the lrc_z2z schedule of a separate patch, and patch 2 is
    # placed mirrored. The right-edge ancillas of the two patches are the seam
    # half-ancillas: each keeps its two data couplers and the link takes the
    # place of the coupler across the seam, so a seam row alternates between an
    # X-type and a Z-type check like a seam ancilla of lrc_z2z. One more pair at
    # the bottom corner, with one data coupler each, measures XX every round.
    qubits_class = RightMirroredQubits
    side = 1
    pair_layer, measurement_layer = 0, 3

    def is_xx_row(self, y: int) -> bool:
        # only the pair at the bottom corner
        return y > self.qubits.bottom(self.separate_patches[0])

    def get_seam_halves(self):
        # the other half-ancillas are already in the ancilla lists
        if not self.linked:
            return []
        y, *halves = self.seam_rows[-1]
        return halves

    def get_inner_rec(self, half: int, t: int):
        x, y = self.loc.get_location(half)
        return self.record.get_record((x - 2, y, t))

    def append_round_detector(self, circuit: stim.Circuit, skip=(), seam_x=True):
        t = self.record.t - 1
        edge = [
            q
            for q in self.x_type_ancillas + self.z_type_ancillas
            if self.is_right_edge(q)
        ]
        self.append_idling_detector(circuit, skip=set(skip) | set(edge))
        seam_x = seam_x and self.linked and self.x_detector
        for row, (y, left, right) in enumerate(self.seam_rows):
            if self.is_xx_row(y):
                if seam_x:
                    self.append_corner_detector(circuit, row, t)
            elif self.is_pair_row(left, t):
                if self.z_detector:
                    self.append_pair_row_detector(circuit, row, t)
            else:
                if seam_x:
                    self.append_bell_x_detector(circuit, row, t)
                if self.z_detector:
                    self.append_bell_z_detector(circuit, row, t)
        if self.linked:
            self.append_byproduct_observable(circuit, t)

    def append_corner_detector(self, circuit: stim.Circuit, row: int, t: int):
        # XX of the bottom row against the previous round
        _, left, right = self.seam_rows[row]
        target_rec = self.get_xx_recs(left, right, t)
        target_rec += self.get_xx_recs(left, right, t - 1)
        if not self.is_pair_row(left, t):
            target_rec.append(self.get_half_rec(self.seam_rows[row - 1][1], t - 1))
        self.append_existing_detector(circuit, target_rec)

    def append_pair_row_detector(self, circuit: stim.Circuit, row: int, t: int):
        # after a Bell pair both halves hold the Z check of their own patch
        for half in self.seam_rows[row][1:]:
            self.append_existing_detector(
                circuit, [self.get_half_rec(half, t), self.get_inner_rec(half, t - 1)]
            )

    def append_bell_x_detector(self, circuit: stim.Circuit, row: int, t: int):
        # the left half of a Bell measurement holds the X check of the row
        target_rec = [self.get_half_rec(self.seam_rows[row][1], t)]
        if row > 0:
            target_rec.append(self.get_half_rec(self.seam_rows[row - 1][1], t - 1))
        self.append_existing_detector(circuit, target_rec)

    def append_bell_z_detector(self, circuit: stim.Circuit, row: int, t: int):
        # The right half of a Bell measurement holds the Z check across the seam.
        # After the split both halves are measured in Z and only their parity is
        # fixed. The previous value is spread over both halves of the row and
        # the Bell-measurement outcome of the row below.
        _, left, right = self.seam_rows[row]
        halves = [right] if self.linked else [left, right]
        target_rec = [self.get_half_rec(half, t) for half in halves]
        target_rec += [self.get_half_rec(half, t - 1) for half in (left, right)]
        target_rec.append(self.get_half_rec(self.seam_rows[row + 1][2], t - 1))
        self.append_existing_detector(circuit, target_rec)

    def append_split_observable(self, circuit: stim.Circuit):
        t = self.record.t - 1
        for y, left, right in self.seam_rows:
            if self.is_xx_row(y):
                # the bottom pair measures XX in both kinds of rounds
                recs = self.get_xx_recs(left, right, t)
            elif not self.is_pair_row(left, t):
                recs = [self.get_half_rec(left, t)]
            else:
                continue
            for target_rec in recs:
                self.append_observable(circuit, target_rec, XX_OBSERVABLE)
