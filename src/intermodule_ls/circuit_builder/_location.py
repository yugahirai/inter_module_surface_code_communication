from ._qubits import Qubits


class Location:
    def __init__(self, qubits: Qubits):
        self.qubits = qubits
        self.num_qubits = 0
        self.site_of = {}  # qubit -> (x, y) on the lattice
        self.qubit_at = {}  # (x, y) -> qubit
        self.offsite_positions = {}  # qubit that is not on the lattice -> (x, y)
        self.data_qubits = set()
        self.x_ancillas = set()
        self.z_ancillas = set()
        self.boundary_ancillas = {}  # (x, y) of a seam tile -> its second ancilla
        self.bell_pairs = {}  # qubits of the gates the pair carries -> (near, far)
        self.seam_partners = {}  # seam ancilla -> its partner in the other module

    def add_qubit(self, x: int, y: int):
        qubit = self.num_qubits
        self.site_of[qubit] = (x, y)
        self.qubit_at[(x, y)] = qubit
        self.num_qubits += 1
        return qubit

    def add_data_qubit(self, x: int, y: int):
        self.data_qubits.add(self.add_qubit(x, y))

    def add_ancilla(self, x: int, y: int, pauli: str):
        ancillas = self.x_ancillas if pauli == "X" else self.z_ancillas
        ancillas.add(self.add_qubit(x, y))

    def add_offsite_qubit(self, x: float, y: float):
        qubit = self.num_qubits
        self.offsite_positions[qubit] = (x, y)
        self.num_qubits += 1
        return qubit

    def get_qubit(self, x: int, y: int):
        return self.qubit_at.get((x, y))

    def get_location(self, qubit: int):
        return self.site_of.get(qubit)

    def get_position(self, qubit: int):
        if qubit in self.offsite_positions:
            return self.offsite_positions[qubit]
        return self.qubits.position(*self.site_of[qubit])

    def add_bell_pair(self, near: int, far: int, *qubits: int):
        self.bell_pairs[frozenset(qubits)] = (near, far)

    def get_bell_pair(self, *qubits: int):
        return self.bell_pairs.get(frozenset(qubits))
