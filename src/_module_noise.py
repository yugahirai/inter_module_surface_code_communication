import stim

from intermodule_ls.circuit_builder._circuit_builder import make_qubits


def get_modules(
    circuit: stim.Circuit, d: int, schedule: str = "lrc_z2z", tels: bool = False
) -> dict[int, int]:
    qubits = make_qubits(d, schedule, tels)
    return {
        qubit: qubits.module(coords[0])
        for qubit, coords in circuit.get_final_qubit_coordinates().items()
    }


def get_bell_qubits(
    circuit: stim.Circuit, d: int, schedule: str = "lrc_z2z", tels: bool = False
) -> set[int]:
    qubits = make_qubits(d, schedule, tels)
    last = qubits.cut - 1
    return {
        qubit
        for qubit, coords in circuit.get_final_qubit_coordinates().items()
        if last < coords[0] <= last + qubits.gap
    }
