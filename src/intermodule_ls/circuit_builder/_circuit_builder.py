import math

import stim
from ._allocation import Allocation
from ._final_measurement import Final_measurement, Final_measurement_nz
from ._merge_bell_pair_meas import Merge_bell_pair_meas
from ._merge_bell_pair_z2z import Merge_bell_pair_z2z
from ._merge_bell_pair_z2z_inward_flip import Merge_bell_pair_z2z_inward_flip
from ._merge_bell_pair_z2z_outward_flip import Merge_bell_pair_z2z_outward_flip
from ._merge_haug import Merge_bp, Merge_haug, Merge_haug_bell
from ._merge_lrc_nz import Merge_lrc_nz, Merge_nz_bell
from ._merge_lrc_z2x import Merge_lrc_z2x
from ._merge_lrc_z2z import Merge_lrc_z2z
from ._nz_surface import NZSurface
from ._qubits import Qubits
from ._record import Record
from ._tels import TELS, TELS_bell_pair_meas, TELSQubits

MERGE_STAGES = {
    "lrc_z2z": Merge_lrc_z2z,
    "lrc_z2x": Merge_lrc_z2x,
    "bell_pair_z2z": Merge_bell_pair_z2z,
    "bell_pair_z2z_inward_flip": Merge_bell_pair_z2z_inward_flip,
    "bell_pair_z2z_outward_flip": Merge_bell_pair_z2z_outward_flip,
    "bell_pair_meas": Merge_bell_pair_meas,
    "lrc_nz": Merge_lrc_nz,
    "nz_bell": Merge_nz_bell,
    "haug": Merge_haug,
    "haug_bell": Merge_haug_bell,
    "bp": Merge_bp,
}
TELS_STAGES = {
    "lrc_z2z": TELS,
    "bell_pair_meas": TELS_bell_pair_meas,
}
# the qubits of a schedule besides the data qubits and one ancilla per plaquette
EXTRA_QUBITS = {
    "bell_pair_z2z": [Allocation.allocate_bell_qubits],
    "bell_pair_meas": [Allocation.allocate_seam_partners],
    "nz_bell": [
        Allocation.allocate_boundary_ancillas,
        Allocation.allocate_nz_bell_qubits,
    ],
    "haug": [Allocation.allocate_merged_boundary_ancillas],
    "haug_bell": [
        Allocation.allocate_merged_boundary_ancillas,
        Allocation.allocate_bell_measurement_qubits,
    ],
    "bp": [
        Allocation.allocate_boundary_ancillas,
        Allocation.allocate_tile_bell_qubits,
    ],
}


def make_qubits(
    d: int, schedule: str = "lrc_z2z", tels: bool = False, P: int = 2, widen: int = 0
) -> Qubits:
    stages = TELS_STAGES if tels else MERGE_STAGES
    if schedule not in stages:
        raise ValueError(
            f"schedule must be one of {list(stages)}{' for TELS' * tels}, "
            f"got {schedule!r}"
        )
    stage = stages[schedule]
    if tels:
        return TELSQubits(d, P, stage.seam_gap, widen=widen)
    return stage.qubits_class(d, stage.seam_gap, stage.boundary_gap, stage.bridge)


def start_circuit(qubits: Qubits, schedule: str):
    alloc = Allocation(qubits)
    for allocate in EXTRA_QUBITS.get(schedule, []):
        allocate(alloc)
    circuit = stim.Circuit()
    alloc.append_coords(circuit)
    return circuit, alloc.loc


def count_merge_rounds(d: int, merge_rounds: float = None) -> int:
    rounds = d if merge_rounds is None else math.ceil(merge_rounds)
    if rounds < 1:
        raise ValueError(f"merge_rounds must be at least 1, got {rounds}")
    return rounds


def build_circuit(
    d: int,
    x_detector: bool = True,
    z_detector: bool = True,
    schedule: str = "lrc_z2z",
    merge_rounds: float = None,
) -> stim.Circuit:
    # merge_rounds: number of merged rounds, rounded up (default: d)
    rounds = count_merge_rounds(d, merge_rounds)
    # merged rounds = 1 (head) + 2 * repetitions (body) + 1 if extra_round
    repetitions, extra_round = (rounds - 1) // 2, rounds % 2 == 0
    qubits = make_qubits(d, schedule)
    circuit, location = start_circuit(qubits, schedule)
    stage = MERGE_STAGES[schedule]
    record = Record()

    merge = stage(location, record, qubits, x_detector, z_detector)
    merge.build(body=repetitions > 0, extra_round=extra_round)
    circuit += merge.head_circuit
    circuit.append("TICK")
    if repetitions:
        repeated_body = merge.body_circuit.copy()
        repeated_body.append("TICK")
        circuit += (repetitions - 1) * repeated_body
        circuit += merge.body_circuit
    if extra_round:
        if repetitions:
            circuit.append("TICK")
        circuit += merge.extra_circuit
    circuit += merge.tail_circuit

    nz = issubclass(stage, NZSurface)
    final_stage = Final_measurement_nz if nz else Final_measurement
    final = final_stage(location, record, qubits, x_detector, z_detector)
    final.switched = merge.switched
    final.build()
    circuit += final.head_circuit
    return circuit.with_inlined_feedback()


def build_tels_circuit(
    d: int,
    P: int = 2,
    x_detector: bool = True,
    z_detector: bool = True,
    schedule: str = "lrc_z2z",
    widen: int = 0,
    merge_rounds: float = None,
) -> stim.Circuit:
    # P: number of logical Bell pairs; widen: see TELSQubits
    qubits = make_qubits(d, schedule, True, P, widen)
    circuit, location = start_circuit(qubits, schedule)
    stage = TELS_STAGES[schedule](location, Record(), qubits, x_detector, z_detector)
    stage.merge_rounds = count_merge_rounds(d, merge_rounds)
    stage.initialize()
    circuit += stage.make_circuit()
    return circuit.with_inlined_feedback()
