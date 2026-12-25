import stim
from ._location import Location
from ._nz_surface import get_tile_pauli
from ._qubits import Qubits


class Allocation:
    def __init__(self, qubits: Qubits):
        self.qubits = qubits
        self.loc = Location(qubits)
        self.right_bounds = qubits.bounds(qubits.patches[1])
        self.merged_bounds = qubits.bounds(qubits.patches)
        self.seam = qubits.right(qubits.patches[0]) + 1
        self.allocate_data_qubits()
        self.allocate_ancilla_qubits()

    def allocate_data_qubits(self):
        for patch in self.qubits.patches:
            left, right, top, bottom = self.qubits.bounds(patch)
            for x in range(left, right + 1, 2):
                for y in range(top, bottom + 1, 2):
                    self.loc.add_data_qubit(x, y)
        left, right, top, bottom = self.merged_bounds
        for x in self.qubits.bridge_columns:
            for y in range(top, bottom + 1, 2):
                self.loc.add_data_qubit(x, y)

    def allocate_ancilla_qubits(self):
        for patch in self.qubits.patches:
            left, right, top, bottom = self.qubits.bounds(patch)
            for x in range(left - 1, right + 2, 2):
                for y in range(top - 1, bottom + 2, 2):
                    if self.loc.get_qubit(x, y) is None:
                        self.loc.add_ancilla(x, y, "X" if y % 4 == x % 4 else "Z")

    def allocate_boundary_ancillas(self, bounds: tuple = None):
        # a second ancilla for the seam tiles of the patch with these bounds
        left, right, top, bottom = self.right_bounds
        x, _ = self.qubits.position(left, top)
        for y in self.get_seam_tile_rows(bounds or self.right_bounds):
            ancilla = self.loc.add_offsite_qubit(x - 1, y)
            self.loc.boundary_ancillas[(self.seam, y)] = ancilla

    def allocate_merged_boundary_ancillas(self):
        self.allocate_boundary_ancillas(self.merged_bounds)

    def allocate_bell_qubits(self):
        for y in self.get_seam_ancilla_rows():
            self.add_bell_pair(
                y - 1,
                self.loc.get_qubit(self.seam, y),
                self.loc.get_qubit(self.seam + 1, y - 1),
                far_row=y,
            )

    def allocate_seam_partners(self):
        for y in self.get_seam_ancilla_rows():
            partner = self.loc.add_offsite_qubit(self.seam + self.qubits.gap, y)
            self.loc.seam_partners[self.loc.get_qubit(self.seam, y)] = partner

    def allocate_nz_bell_qubits(self):
        for y in self.get_seam_tile_rows():
            for data_y in (y - 1, y + 1):
                data = self.loc.get_qubit(self.seam + 1, data_y)
                if data is not None:
                    row = (y + data_y) / 2
                    self.add_bell_pair(row, self.loc.get_qubit(self.seam, y), data)

    def allocate_tile_bell_qubits(self):
        for y in self.get_seam_tile_rows():
            self.add_bell_pair(y, self.loc.get_qubit(self.seam, y))

    def allocate_bell_measurement_qubits(self):
        for y in self.get_seam_tile_rows():
            self.add_bell_pair(
                y,
                self.loc.get_qubit(self.seam, y),
                self.loc.boundary_ancillas[(self.seam, y)],
            )

    def get_seam_ancilla_rows(self):
        left, right, top, bottom = self.merged_bounds
        return range(top + 1, bottom + 2, 2)

    def get_seam_tile_rows(self, bounds: tuple = None):
        bounds = bounds or self.merged_bounds
        left, right, top, bottom = bounds
        return [
            y
            for y in range(top - 1, bottom + 2, 2)
            if get_tile_pauli(bounds, self.seam, y) is not None
        ]

    def add_bell_pair(self, row: float, *qubits: int, far_row: float = None):
        if far_row is None:
            far_row = row
        near = self.loc.add_offsite_qubit(self.seam + 1, row)
        far = self.loc.add_offsite_qubit(self.seam + self.qubits.gap, far_row)
        self.loc.add_bell_pair(near, far, *qubits)

    def append_coords(self, circuit: stim.Circuit):
        for qubit in range(self.loc.num_qubits):
            circuit.append("QUBIT_COORDS", [qubit], list(self.loc.get_position(qubit)))
