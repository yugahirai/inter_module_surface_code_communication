from ._merge_bell_pair_z2z import BellSeam
from ._merge_lrc_nz import Merge_lrc_nz
from ._nz_surface import BELL_MEASUREMENT, BELL_PAIR, NZ_ORDER, Check


class Merge_haug(Merge_lrc_nz):
    seam_gap = 4
    boundary_gap = 2
    bridge = False
    mirrored_module = 1
    link = BELL_MEASUREMENT

    def get_order(self, pauli: str, ancilla: int):
        order = NZ_ORDER[pauli]
        if self.record.t % 2 == 0:
            order = [(dx, -dy) for dx, dy in order]
        if self.get_module(ancilla) == self.mirrored_module:
            order = [(-dx, dy) for dx, dy in order]
        return order

    def append_round(self, circuit, previous: list = None):
        if previous is None:
            previous = self.checks
        self.checks = self.make_checks()
        super().append_round(circuit, previous)

    def make_check(self, patch, x: int, y: int, pauli: str):
        if patch != self.merged_patch or x != self.seam:
            return super().make_check(patch, x, y, pauli)
        ancilla, partner = self.get_seam_qubits(x, y)
        return Check(
            ancilla,
            pauli,
            self.get_layer_data(patch, x, y, pauli, ancilla, sides=(-1,)),
            partner,
            self.get_layer_data(patch, x, y, pauli, partner, sides=(1,)),
            self.link,
        )

    def get_seam_qubits(self, x: int, y: int):
        return self.loc.get_qubit(x, y), self.loc.boundary_ancillas[(x, y)]


class Merge_haug_bell(BellSeam, Merge_haug):
    seam_gap = 5
    boundary_gap = 1


class Merge_bp(Merge_haug):
    seam_gap = 5
    boundary_gap = 1
    mirrored_module = 0
    link = BELL_PAIR

    def get_seam_qubits(self, x: int, y: int):
        return self.loc.get_bell_pair(self.loc.get_qubit(x, y))
