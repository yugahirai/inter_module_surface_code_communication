from ._merge_bell_pair_z2z import BellSeam
from ._nz_surface import NZSurface
from ._surface_base import XX_OBSERVABLE, ZZ_OBSERVABLE


class Merge_lrc_nz(NZSurface):
    seam_gap = 4
    bridge = True

    def make_head_circuit(self):
        self.set_patches([self.merged_patch])
        self.append_first_reset(self.head_circuit)
        started = self.get_started_checks(self.data_list)
        self.append_round(self.head_circuit, previous=started)

    def make_body_circuit(self):
        self.append_round(self.body_circuit)
        self.body_circuit.append("TICK")
        self.append_round(self.body_circuit)

    def make_extra_round_circuit(self):
        self.append_round(self.extra_circuit)

    def make_tail_circuit(self):
        self.append_seam_observable(self.tail_circuit, XX_OBSERVABLE)
        merged = self.checks
        self.set_patches(self.separate_patches)
        self.append_bridge_measurement(self.tail_circuit, ZZ_OBSERVABLE)
        self.tail_circuit.append("TICK")
        self.append_round(self.tail_circuit, previous=merged)


class Merge_nz_bell(BellSeam, Merge_lrc_nz):
    seam_gap = 5
    boundary_gap = 1
    bridge = False
