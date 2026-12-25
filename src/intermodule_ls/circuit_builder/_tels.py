from dataclasses import dataclass

import numpy as np
import stim

from ._merge_bell_pair_meas import PairMeasurementSeam
from ._qubits import Qubits
from ._surface_base import SurfaceBase

LEFT_RAIL, LEFT_CODE, RIGHT_CODE, RIGHT_RAIL = range(4)
RAILS = (LEFT_RAIL, RIGHT_RAIL)
COLUMNS = 4

NW, NE, SW = (-1, -1), (1, -1), (-1, 1)


class TELSQubits(Qubits):
    # widen: extra data columns on the outer side of the left and the right rail,
    # so the vertical lattice surgery paths are d + widen columns wide
    def __init__(
        self,
        d: int,
        P: int = 2,
        gap: int = 0,
        boundary_gap: int = 0,
        widen: int = 0,
    ):
        super().__init__(d, gap, boundary_gap)
        self.extra = 2 * widen
        self.pitch = 2 * d
        self.rows = P + 1
        width = 2 * self.pitch - 2
        bottom = self.rows * self.pitch - 2
        self.patch_bounds = {
            1: (-self.extra, width, 0, bottom),
            2: (2 * self.pitch, 2 * self.pitch + width + self.extra, 0, bottom),
            (1, 2): (-self.extra, COLUMNS * self.pitch - 2 + self.extra, 0, bottom),
        }
        self.cut = self.left(2)

    def cell(self, x: int, y: int):
        column = min(max(x // self.pitch, LEFT_RAIL), RIGHT_RAIL)
        return (column, y // self.pitch)

    def cell_bounds(self, cell):
        column, row = cell
        left, top = column * self.pitch, row * self.pitch
        right = left + self.pitch - 2
        if column == LEFT_RAIL:
            left -= self.extra
        if column == RIGHT_RAIL:
            right += self.extra
        return left, right, top, top + self.pitch - 2


@dataclass(frozen=True)
class Region:
    cells: frozenset
    merged: bool = False

    def joined_h(self, a, b) -> bool:
        return a == b or (self.merged and a[1] == b[1])

    def joined_v(self, a, b) -> bool:
        return a == b or (self.merged and a[0] == b[0] and a[0] in RAILS)


@dataclass
class Outcome:
    index: int
    x: float
    y: float
    layer: int
    kind: str


def reduce(vector: int, mask: int, basis: dict):
    while vector:
        high = vector.bit_length() - 1
        if high not in basis:
            break
        vector ^= basis[high][0]
        mask ^= basis[high][1]
    return vector, mask


def insert(vector: int, mask: int, basis: dict):
    vector, mask = reduce(vector, mask, basis)
    if vector:
        basis[vector.bit_length() - 1] = (vector, mask)
    return vector, mask


class TELS(SurfaceBase):
    seam_gap = 4
    merge_rounds = None  # number of merged rounds, set by build_tels_circuit
    SCRAMBLE = 0.75
    SHOTS = 256
    MARGIN = 64  # a sample needs this many more shots than candidate outcomes
    RADIUS = 4

    def initialize(self):
        super().initialize()
        q = self.qubits
        self.all_cells = frozenset(
            (column, row) for column in range(COLUMNS) for row in range(q.rows)
        )
        self.pair_cells = frozenset(
            (column, row)
            for column in (LEFT_CODE, RIGHT_CODE)
            for row in range(1, q.rows)
        )
        self.left, self.right, self.top, self.bottom = q.bounds((1, 2))
        self.outcomes: list[Outcome] = []
        self.pieces: list[stim.Circuit] = []

    def get_cell_data(self, cells) -> list[int]:
        return [
            q
            for q in self.data_list
            if self.qubits.cell(*self.loc.get_location(q)) in cells
        ]

    def get_data_at(self, region: Region, x: int, y: int):
        qubit_index = self.loc.get_qubit(x, y)
        if qubit_index not in self.loc.data_qubits:
            return None, None
        cell = self.qubits.cell(x, y)
        if cell not in region.cells:
            return None, None
        return qubit_index, cell

    def get_roles(self, region: Region, even_round: bool):
        roles = {}
        for qubit_index in [*self.loc.x_ancillas, *self.loc.z_ancillas]:
            x, y = self.loc.get_location(qubit_index)
            if y < self.top:
                continue
            nw, nw_cell = self.get_data_at(region, x + NW[0], y + NW[1])
            ne, ne_cell = self.get_data_at(region, x + NE[0], y + NE[1])
            sw, sw_cell = self.get_data_at(region, x + SW[0], y + SW[1])
            z_pair = None
            if nw is not None and sw is not None and region.joined_v(nw_cell, sw_cell):
                z_pair = (nw, sw)
            x_pair = None
            if nw is not None and ne is not None and region.joined_h(nw_cell, ne_cell):
                x_pair = (nw, ne)
            elif region.merged and (nw is None) != (ne is None):
                outside = (x + NW[0] < self.left) or (x + NE[0] > self.right)
                if outside:
                    x_pair = (nw, ne)
            if z_pair is None and x_pair is None:
                continue
            z_start = (qubit_index in self.loc.x_ancillas) == even_round
            roles[qubit_index] = (z_pair, x_pair, z_start)
        return roles

    def add_outcomes(self, circuit: stim.Circuit, entries: list, layer: int):
        first = circuit.num_measurements - len(entries)
        for k, (x, y, kind) in enumerate(entries):
            index = self.first_index + first + k
            self.outcomes.append(Outcome(index, x, y, layer, kind))

    def get_link_qubits(self, region: Region) -> list[int]:
        return []

    def append_link_measurement(self, circuit: stim.Circuit):
        pass

    def append_code_round(
        self,
        circuit: stim.Circuit,
        region: Region,
        even_round: bool,
        layer: int,
        reset_data: list = (),
        measure_data: list = (),
    ):
        roles = self.get_roles(region, even_round)
        ancillas = sorted(roles, key=lambda q: self.loc.get_location(q)[::-1])
        hadamard_before, hadamard_after = [], []
        layers = [[] for _ in range(4)]
        kinds = {}
        for ancilla in ancillas:
            z_pair, x_pair, z_start = roles[ancilla]
            if x_pair is not None:
                if z_pair is None or not z_start:
                    hadamard_before.append(ancilla)
                if z_pair is None or z_start:
                    hadamard_after.append(ancilla)
                nw, ne = x_pair
                if nw is not None:
                    layers[3 if z_start else 0] += [ancilla, nw]
                if ne is not None:
                    layers[2 if z_start else 1] += [ancilla, ne]
            if z_pair is not None:
                nw, sw = z_pair
                layers[0 if z_start else 3] += [nw, ancilla]
                layers[1 if z_start else 2] += [sw, ancilla]
            ends_z = z_pair is not None and (x_pair is None or not z_start)
            kinds[ancilla] = "Z" if ends_z else "X"

        link_qubits = self.get_link_qubits(region)
        self.append_gate(circuit, "R", ancillas + link_qubits + list(reset_data))
        circuit.append("TICK")
        self.append_gate_layers(circuit, hadamard_before, layers, hadamard_after)
        self.append_link_measurement(circuit)
        self.append_gate(circuit, "M", ancillas)
        self.add_outcomes(
            circuit, [(*self.loc.get_location(q), kinds[q]) for q in ancillas], layer
        )
        if measure_data:
            self.append_gate(circuit, "M", list(measure_data))
            self.add_outcomes(
                circuit, [(*self.loc.get_location(q), "Z") for q in measure_data], layer
            )

    def get_code_tiles(self, cell, exchanged: bool):
        left, right, top, bottom = self.qubits.cell_bounds(cell)
        tiles = []
        for x in range(left + 1, right + 2, 2):
            for y in range(top + 1, bottom + 2, 2):
                pauli = "X" if x % 4 == y % 4 else "Z"
                if exchanged:
                    pauli = "Z" if pauli == "X" else "X"
                if pauli == "X" and x == right + 1:
                    continue
                if pauli == "Z" and y == bottom + 1:
                    continue
                sites = [(x + dx, y + dy) for dx in (-1, 1) for dy in (-1, 1)]
                data = [
                    self.loc.get_qubit(*site)
                    for site in sites
                    if left <= site[0] <= right and top <= site[1] <= bottom
                ]
                tiles.append((pauli, data))
        offset = 2 if exchanged else 0
        for x in range(left + 1, right, 2):
            if x % 4 == (top - 1 + offset) % 4:
                pair = [(x - 1, top), (x + 1, top)]
                tiles.append(("X", [self.loc.get_qubit(*site) for site in pair]))
        for y in range(top + 1, bottom, 2):
            if y % 4 == (left + 1 + offset) % 4:
                pair = [(left, y - 1), (left, y + 1)]
                tiles.append(("Z", [self.loc.get_qubit(*site) for site in pair]))
        return tiles

    def append_code_measurement(
        self, circuit: stim.Circuit, cells, exchanged: bool, layer: int
    ):
        entries = []
        for cell in sorted(cells):
            for pauli, data in self.get_code_tiles(cell, exchanged):
                self.append_mpp(circuit, pauli, data)
                sites = [self.loc.get_location(q) for q in data]
                x = sum(site[0] for site in sites) / len(sites)
                y = sum(site[1] for site in sites) / len(sites)
                entries.append((x, y, pauli))
        self.add_outcomes(circuit, entries, layer)

    def get_logical(self, row: int, pauli: str):
        data = []
        for column in (LEFT_CODE, RIGHT_CODE):
            left, right, top, bottom = self.qubits.cell_bounds((column, row))
            if pauli == "Z":
                data += [self.loc.get_qubit(x, top) for x in range(left, right + 1, 2)]
            else:
                x = right if column == LEFT_CODE else left
                data += [self.loc.get_qubit(x, y) for y in range(top, bottom + 1, 2)]
        return data

    def append_logical_mpp(self, circuit: stim.Circuit, layer: int):
        self.logical = {}
        entries = []
        for row in range(1, self.qubits.rows):
            for k, pauli in enumerate("ZX"):
                self.append_mpp(circuit, pauli, self.get_logical(row, pauli))
                self.logical[2 * (row - 1) + k] = (
                    self.first_index + circuit.num_measurements - 1
                )
                left, right, top, bottom = self.qubits.cell_bounds((LEFT_CODE, row))
                entries.append((right + 1, top, None))
        self.add_outcomes(circuit, entries, layer)

    def make_pieces(self):
        self.outcomes = []
        self.pieces = []
        self.first_index = 0
        frame = Region(self.all_cells, merged=True)

        def start_piece():
            self.first_index = sum(piece.num_measurements for piece in self.pieces)
            piece = stim.Circuit()
            self.pieces.append(piece)
            return piece, len(self.pieces) - 1

        rounds = self.merge_rounds
        other_data = self.get_cell_data(self.all_cells - self.pair_cells)
        even_round = True
        for k in range(rounds):
            piece, layer = start_piece()
            self.append_code_round(
                piece,
                frame,
                even_round,
                layer,
                reset_data=self.data_list if k == 0 else (),
                measure_data=other_data if k == rounds - 1 else (),
            )
            if k == 0:
                self.first_frame_layer = layer
            self.last_frame_layer = layer
            even_round = not even_round

        piece, layer = start_piece()
        self.append_code_round(piece, Region(self.pair_cells), even_round, layer)

        piece, layer = start_piece()
        self.final_layer = layer
        self.append_code_measurement(
            piece, self.pair_cells, exchanged=not even_round, layer=layer
        )
        self.append_logical_mpp(piece, layer)

    def join(self, pieces: list, annotations: dict = None) -> stim.Circuit:
        circuit = stim.Circuit()
        for k, piece in enumerate(pieces):
            if k:
                circuit.append("TICK")
            circuit += piece
            if annotations and k in annotations:
                circuit += annotations[k]
        return circuit

    def sample_columns(self, pieces: list, scramble: int = None, shots: int = None):
        shots = shots or self.SHOTS
        circuit = stim.Circuit()
        for k, piece in enumerate(pieces):
            if k:
                circuit.append("TICK")
            if k != scramble:
                circuit += piece
                continue
            scrambled = False
            for instruction in piece:
                circuit.append(instruction)
                if instruction.name == "TICK" and not scrambled:
                    circuit.append("DEPOLARIZE1", self.data_list, self.SCRAMBLE)
                    scrambled = True
        samples = circuit.compile_sampler(seed=shots + len(pieces)).sample(shots)
        packed = np.packbits(samples, axis=0, bitorder="little")
        columns = [
            int.from_bytes(packed[:, j].tobytes(), "little")
            for j in range(packed.shape[1])
        ]
        return columns, (1 << shots) - 1

    @staticmethod
    def solve(target: int, ones: int, columns: list):
        basis = {}
        for k, column in enumerate(columns):
            insert(column, 1 << k, basis)
        for vector in (target, target ^ ones):
            vector, mask = reduce(vector, 0, basis)
            if not vector:
                return [k for k in range(len(columns)) if mask >> k & 1]
        return None

    def get_square(self, outcome: Outcome):
        return (int(outcome.x // self.RADIUS), int(outcome.y // self.RADIUS))

    def find_detectors(self):
        by_layer = {}
        for outcome in self.outcomes:
            by_layer.setdefault(outcome.layer, []).append(outcome)
        detectors = {}
        for layer in range(len(self.pieces)):
            scramble = layer - 1 if layer >= 1 else None
            columns, ones = self.sample_columns(self.pieces[: layer + 1], scramble)
            window = {}
            for other in by_layer[layer] + by_layer.get(layer - 1, []):
                window.setdefault(self.get_square(other), []).append(other)
            found = []
            for outcome in by_layer[layer]:
                if outcome.kind is None:
                    continue
                if not (self.x_detector if outcome.kind == "X" else self.z_detector):
                    continue
                square = self.get_square(outcome)
                candidates = [
                    other
                    for dx in (-1, 0, 1)
                    for dy in (-1, 0, 1)
                    for other in window.get((square[0] + dx, square[1] + dy), ())
                    if other.index < outcome.index
                    and other.kind == outcome.kind
                    and abs(other.x - outcome.x) <= self.RADIUS
                    and abs(other.y - outcome.y) <= self.RADIUS
                ]
                is_data = outcome.x % 2 == 0 and outcome.y % 2 == 0
                first_layer = layer if is_data else layer - 1
                candidates.sort(
                    key=lambda other: (
                        other.layer != first_layer,
                        abs(other.x - outcome.x) + abs(other.y - outcome.y),
                    )
                )
                solution = self.solve(
                    columns[outcome.index],
                    ones,
                    [columns[other.index] for other in candidates],
                )
                if solution is not None:
                    indices = [outcome.index] + [candidates[k].index for k in solution]
                    found.append((outcome, indices))
            if layer == self.first_frame_layer and self.x_detector:
                found += self.find_global_detectors(layer, found)
            detectors[layer] = found
        return detectors

    def find_global_detectors(self, layer: int, local: list):
        explained = {outcome.index for outcome, _ in local}
        window = [
            outcome
            for outcome in self.outcomes
            if outcome.kind == "X"
            and outcome.layer == layer
            and outcome.index not in explained
        ]
        columns, ones = self.sample_columns(
            self.pieces[: layer + 1], shots=len(window) + self.SHOTS
        )
        found = []
        basis = {}
        for k, outcome in enumerate(window):
            vector, mask = insert(columns[outcome.index], 1 << k, basis)
            if not vector:
                indices = [window[j].index for j in range(len(window)) if mask >> j & 1]
                found.append((outcome, indices))
        return found

    def find_observables(self):
        shots = 4 * self.SHOTS
        columns, ones = self.sample_columns(self.pieces, shots=shots)
        found = {}
        for log_number, index in self.logical.items():
            basis = "ZX"[log_number % 2]
            row = log_number // 2 + 1
            for candidates in self.get_observable_candidates(basis, row):
                if len(candidates) + self.MARGIN > shots:
                    # with more candidates than shots anything looks solvable
                    continue
                solution = self.solve(
                    columns[index],
                    ones,
                    [columns[outcome.index] for outcome in candidates],
                )
                if solution is not None:
                    break
            else:
                candidates, solution = self.find_wide_observable(basis, index)
                if solution is None:
                    raise RuntimeError(
                        f"no outcomes found for the logical {basis}{basis} "
                        f"of the pair of rung {row}"
                    )
            found[log_number] = [candidates[k].index for k in solution]
        return found

    def find_wide_observable(self, basis: str, index: int):
        # With more merged rounds than (d + 1) / 2 the last data outcomes are not
        # enough: the ancilla outcomes are needed too. First those from the last
        # merged round on, then all of them.
        for first_layer in (self.last_frame_layer, 0):
            candidates = [
                outcome
                for outcome in self.outcomes
                if outcome.kind == basis and outcome.layer >= first_layer
            ]
            candidates.sort(key=lambda o: (-o.layer, abs(o.y), o.x))
            columns, ones = self.sample_columns(
                self.pieces, shots=len(candidates) + self.SHOTS
            )
            solution = self.solve(
                columns[index], ones, [columns[outcome.index] for outcome in candidates]
            )
            if solution is not None:
                break
        return candidates, solution

    def get_observable_candidates(self, basis: str, row: int):
        q = self.qubits
        left, right, top, bottom = q.cell_bounds((LEFT_CODE, row))
        if basis == "X":
            return [
                [
                    outcome
                    for outcome in self.outcomes
                    if outcome.layer == self.first_frame_layer
                    and outcome.kind == "X"
                    and outcome.x == right + 1
                    and top < outcome.y <= bottom + 1
                ]
            ]
        data_outcomes = [
            outcome
            for outcome in self.outcomes
            if outcome.kind == "Z"
            and outcome.layer == self.last_frame_layer
            and outcome.x % 2 == 0
            and outcome.y % 2 == 0
        ]
        upper = q.pitch - 2
        left_column = q.cell_bounds((LEFT_RAIL, 0))[1]
        rail_left, rail_right = q.cell_bounds((RIGHT_RAIL, 0))[:2]

        def rectangle(right_column: int, slack: int):
            return [
                outcome
                for outcome in data_outcomes
                if (
                    outcome.y in (top, upper)
                    and left_column - slack <= outcome.x <= right_column + slack
                )
                or (
                    upper <= outcome.y <= top
                    and min(abs(outcome.x - left_column), abs(outcome.x - right_column))
                    <= slack
                )
            ]

        attempts = [
            rectangle(right_column, slack)
            for slack in (0, 2)
            for right_column in range(rail_left, rail_right + 1, 2)
        ]
        ranked = sorted(
            data_outcomes, key=lambda outcome: (abs(outcome.y - top), outcome.x)
        )
        ranked += [
            outcome
            for outcome in self.outcomes
            if outcome.kind == "Z"
            and outcome.layer == self.final_layer
            and outcome.y < top
        ]
        attempts.append(ranked)
        return attempts

    def make_circuit(self) -> stim.Circuit:
        self.make_pieces()
        detectors = self.find_detectors()
        observables = self.find_observables()
        totals, total = [], 0
        for piece in self.pieces:
            total += piece.num_measurements
            totals.append(total)
        annotations = {}
        for layer, found in detectors.items():
            annotation = stim.Circuit()
            for outcome, indices in found:
                annotation.append(
                    "DETECTOR",
                    [stim.target_rec(i - totals[layer]) for i in sorted(indices)],
                    [outcome.x, outcome.y, layer],
                )
            annotations[layer] = annotation
        circuit = self.join(self.pieces, annotations)
        for log_number, indices in sorted(observables.items()):
            for index in sorted(indices + [self.logical[log_number]]):
                circuit.append(
                    "OBSERVABLE_INCLUDE", [stim.target_rec(index - total)], log_number
                )
        return circuit


class TELS_bell_pair_meas(PairMeasurementSeam, TELS):
    def get_link_qubits(self, region: Region) -> list[int]:
        return list(self.loc.seam_partners.values()) if region.merged else []

    def append_link_measurement(self, circuit: stim.Circuit):
        # The partner outcomes are no TELS outcomes: the feedback corrects the
        # circuit, and inlining it puts them into the detectors and observables.
        self.append_feedback_measurement(circuit, self.byproducts)
