import hashlib
import json

import numpy as np
import stim

from intermodule_ls.circuit_builder._paths import PROJECT_DIR

CACHE_DIR = PROJECT_DIR / ".cache" / "noiseless_ends"

ROUNDS_BEFORE = 2
ROUNDS_AFTER = 1


def product_targets(pauli):
    targets = []
    for q in pauli.pauli_indices():
        targets += [stim.target_pauli(q, "_XYZ"[pauli[q]]), stim.target_combiner()]
    return targets[:-1]


def pauli_on(n_qubits, qubits, letter):
    pauli = stim.PauliString(n_qubits)
    for q in qubits:
        pauli[q] = letter
    return pauli


def detectors_of(circuit):
    measured, found = 0, []
    for position, inst in enumerate(circuit):
        if inst.name == "DETECTOR":
            records = [measured + target.value for target in inst.targets_copy()]
            found.append(dict(position=position, records=records, inst=inst))
        measured += inst.num_measurements
    return found


def regions_at(circuit, tick, detectors):
    if not detectors:
        return {}
    regions = circuit.detecting_regions(
        targets=[f"D{d}" for d in detectors],
        ticks=[tick],
        ignore_anticommutation_errors=True,
    )
    return {
        target.val: per_tick[tick]
        for target, per_tick in regions.items()
        if tick in per_tick and per_tick[tick].weight
    }


def extends_span(span, pauli):
    xs, zs = pauli.to_numpy()
    vector = int.from_bytes(np.packbits(np.concatenate([xs, zs])).tobytes(), "big")
    while vector:
        top = vector.bit_length()
        if top not in span:
            span[top] = vector
            return True
        vector ^= span[top]
    return False


def is_z_type(pauli):
    return set(pauli) <= {0, 3}


def start_regions(circuit, tick, detectors, straddles):
    regions = regions_at(circuit, tick, detectors)
    return {
        d: region
        for d, region in regions.items()
        if straddles(d) or not is_z_type(region)
    }


def end_regions(circuit, tick, detectors, straddles):
    regions = regions_at(circuit, tick, detectors)
    span = {}
    for d, region in regions.items():
        if straddles(d):
            extends_span(span, region)
    return {
        d: region
        for d, region in sorted(regions.items())
        if straddles(d) or extends_span(span, region)
    }


def solve_gf2(matrix, rhs):
    matrix, rhs = matrix.copy(), rhs.copy()
    pivots = []
    for column in range(matrix.shape[1]):
        row = len(pivots)
        if row == len(matrix):
            break
        hits = np.flatnonzero(matrix[row:, column])
        if not len(hits):
            continue
        pivot = row + hits[0]
        matrix[[row, pivot]] = matrix[[pivot, row]]
        rhs[[row, pivot]] = rhs[[pivot, row]]
        others = np.flatnonzero(matrix[:, column])
        others = others[others != row]
        matrix[others] ^= matrix[row]
        rhs[others] ^= rhs[row]
        pivots.append(column)
    if rhs[len(pivots) :].any():
        raise ValueError("the logical Z operators are not independent")
    solution = np.zeros((matrix.shape[1], rhs.shape[1]), dtype=bool)
    solution[pivots] = rhs[: len(pivots)]
    return solution


def dual_x_logicals(z_stabilizers, z_logicals):
    qubits = sorted({q for support in z_stabilizers + z_logicals for q in support})
    column = {q: n for n, q in enumerate(qubits)}
    rows = z_stabilizers + z_logicals
    matrix = np.zeros((len(rows), len(qubits)), dtype=bool)
    for n, support in enumerate(rows):
        matrix[n, [column[q] for q in support]] = True
    rhs = np.zeros((len(rows), len(z_logicals)), dtype=bool)
    rhs[len(z_stabilizers) :] = np.eye(len(z_logicals), dtype=bool)
    solution = solve_gf2(matrix, rhs)
    return [
        [qubits[n] for n in np.flatnonzero(solution[:, i])]
        for i in range(len(z_logicals))
    ]


def solve_logicals(window, held, letter, supports):
    n_qubits, inside = window.num_qubits, window.num_measurements
    circuit = window.copy()
    circuit.append("M" if letter == "Z" else "MX", held)
    identity = stim.PauliString(n_qubits)
    flows = [
        stim.Flow(input=pauli_on(n_qubits, support, letter), output=identity)
        for support in supports
    ]
    logicals = []
    for i, solved in enumerate(circuit.solve_flow_measurements(flows)):
        if solved is None:
            raise ValueError(f"logical {letter} number {i} is not kept by the circuit")
        records = sorted(m % circuit.num_measurements for m in solved)
        logicals.append(
            dict(
                letter=letter,
                start=sorted(supports[i]),
                records=[m for m in records if m < inside],
                end=[held[m - inside] for m in records if m >= inside],
            )
        )
    return logicals


def folded(blocks):
    texts = [str(block) for block in blocks]
    best = (0, 0, 1)
    for period in (1, 2):
        for start in range(len(blocks)):
            unit = texts[start : start + period]
            count = 1
            while texts[start + count * period : start + (count + 1) * period] == unit:
                count += 1
            if count > 1 and count * period > best[0]:
                best = (count * period, start, period)
    covered, start, period = best
    out = stim.Circuit()
    for block in blocks[:start]:
        out += block
    if covered:
        body = stim.Circuit()
        for block in blocks[start : start + period]:
            body += block
        out.append(stim.CircuitRepeatBlock(covered // period, body))
    for block in blocks[start + covered :]:
        out += block
    return out


def rebuild(builder, raw, observables):
    round_end = builder.round_end
    first, last = ROUNDS_BEFORE - 1, ROUNDS_BEFORE + builder.rounds - 1
    (i0, m0), (i1, m1) = round_end[first], round_end[last]
    found = detectors_of(raw)
    first_round_end = round_end[first + 1][1]
    early = [
        d
        for d, v in enumerate(found)
        if min(v["records"]) < first_round_end and max(v["records"]) >= m0
    ]
    late = [d for d, v in enumerate(found) if max(v["records"]) >= m1]
    start_region = start_regions(
        raw, raw[:i0].num_ticks, early, lambda d: min(found[d]["records"]) < m0
    )
    end_region = end_regions(
        raw, raw[:i1].num_ticks, late, lambda d: min(found[d]["records"]) < m1
    )
    kept = {
        d: detector
        for d, detector in enumerate(found)
        if any(m0 <= m < m1 for m in detector["records"]) or d in end_region
    }
    starting = [d for d in kept if min(kept[d]["records"]) < m0 or d in start_region]
    ending = [d for d in kept if max(kept[d]["records"]) >= m1]

    out = stim.Circuit()
    for inst in raw:
        if inst.name == "QUBIT_COORDS":
            out.append(inst)
    start_record = {}
    for d in starting:
        if d in start_region:
            start_record[d] = len(start_record)
            out.append("MPP", product_targets(start_region[d]))
    n_start = len(start_record)

    window = stim.Circuit()
    for inst in raw[i0:i1]:
        if inst.name != "DETECTOR":
            window.append(inst)
    held = sorted({q for region in end_region.values() for q in region.pauli_indices()})
    z_supports = [[builder.q[cell] for cell in cells] for cells in observables]
    z_stabilizers = [
        region.pauli_indices() for region in start_region.values() if is_z_type(region)
    ]
    x_supports = dual_x_logicals(z_stabilizers, z_supports)
    logicals = solve_logicals(window, held, "Z", z_supports)
    logicals += solve_logicals(window, held, "X", x_supports)
    for n, logical in enumerate(logicals):
        targets = [stim.target_pauli(q, logical["letter"]) for q in logical["start"]]
        out.append("OBSERVABLE_INCLUDE", targets, n)

    new_id = {}

    def add_detector(circuit, d, measured, extra=()):
        records = [m - m0 + n_start for m in kept[d]["records"] if m0 <= m < m1]
        if d in start_record:
            records.append(start_record[d])
        records += extra
        x, y, _ = kept[d]["inst"].gate_args_copy()
        targets = [stim.target_rec(m - measured) for m in sorted(records)]
        circuit.append("DETECTOR", targets, [x, y, 0])
        new_id[d] = len(new_id)

    blocks = []
    for r in range(first + 1, last + 1):
        (begin, m_begin), (end, m_end) = round_end[r - 1], round_end[r]
        block = stim.Circuit()
        for inst in raw[begin:end]:
            if inst.name != "DETECTOR":
                block.append(inst)
        for d, detector in kept.items():
            if d not in ending and m_begin <= max(detector["records"]) < m_end:
                add_detector(block, d, m_end - m0 + n_start)
        block.append("SHIFT_COORDS", [], [0, 0, 1])
        blocks.append(block)
    out += folded(blocks)

    out.append("TICK")
    measured = m1 - m0 + n_start
    for d in ending:
        extra = []
        if d in end_region:
            out.append("MPP", product_targets(end_region[d]))
            extra = [measured]
            measured += 1
        add_detector(out, d, measured, extra)
    for n, logical in enumerate(logicals):
        targets = [stim.target_pauli(q, logical["letter"]) for q in logical["end"]]
        targets += [stim.target_rec(m + n_start - measured) for m in logical["records"]]
        out.append("OBSERVABLE_INCLUDE", targets, n)
    return dict(circuit=str(out), detector_ids=new_id)


def with_noiseless_ends(builder, raw):
    # raw has ROUNDS_BEFORE more rounds at the start and ROUNDS_AFTER more at the end.
    # They are replaced by noiseless measurements of the stabilizers and of the
    # logical operators; the result is kept in .cache/, since it takes long to find
    observables = list(builder.surface.logical_z_cells(builder.L).values())
    key = f"{raw}\n{observables}\n{builder.rounds}"
    path = CACHE_DIR / f"{hashlib.sha256(key.encode()).hexdigest()}.json"
    if path.exists():
        built = json.loads(path.read_text())
    else:
        built = rebuild(builder, raw, observables)
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps(built))
    detector_ids = {int(old): new for old, new in built["detector_ids"].items()}
    return stim.Circuit(built["circuit"]), detector_ids
