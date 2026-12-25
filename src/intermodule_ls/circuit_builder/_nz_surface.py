from dataclasses import dataclass

import stim
from ._surface_base import SurfaceBase

NZ_ORDER = {
    "X": [(-1, -1), (1, -1), (-1, 1), (1, 1)],
    "Z": [(-1, -1), (-1, 1), (1, -1), (1, 1)],
}

BELL_PAIR = "pair"
BELL_MEASUREMENT = "measurement"
BELL_MEASUREMENT_LAYER = {"X": 3, "Z": 2}


def get_tile_pauli(bounds: tuple, x: int, y: int):
    left, right, top, bottom = bounds
    pauli = "X" if x % 4 == y % 4 else "Z"
    inside_x = left < x < right
    inside_y = top < y < bottom
    if inside_x and inside_y:
        return pauli
    if inside_x and pauli == "X" and y in (top - 1, bottom + 1):
        return pauli
    if inside_y and pauli == "Z" and x in (left - 1, right + 1):
        return pauli
    return None


@dataclass(frozen=True)
class Check:
    ancilla: int
    pauli: str
    data: tuple
    partner: int = None
    partner_data: tuple = ()
    link: str = None

    @property
    def support(self):
        return frozenset(q for q in self.data + self.partner_data if q is not None)

    @property
    def qubits(self):
        return [self.ancilla] if self.partner is None else [self.ancilla, self.partner]

    @property
    def outcome_qubits(self):
        return self.qubits if self.link == BELL_PAIR else [self.ancilla]


class NZSurface(SurfaceBase):
    def initialize(self):
        super().initialize()
        self.checks = self.make_checks()
        self.measured_checks: list[Check] = []
        self.partner_byproducts: list[tuple[int, stim.PauliString]] = []

    def make_checks(self):
        checks = []
        for patch in self.patches:
            bounds = self.qubits.bounds(patch)
            left, right, top, bottom = bounds
            for x in range(left - 1, right + 2, 2):
                for y in range(top - 1, bottom + 2, 2):
                    pauli = get_tile_pauli(bounds, x, y)
                    if pauli is not None:
                        checks.append(self.make_check(patch, x, y, pauli))
        return checks

    def make_check(self, patch, x: int, y: int, pauli: str):
        ancilla = self.get_ancilla(patch, x, y)
        return Check(ancilla, pauli, self.get_layer_data(patch, x, y, pauli, ancilla))

    def get_layer_data(
        self, patch, x: int, y: int, pauli: str, ancilla: int, sides: tuple = (-1, 1)
    ):
        left, right, top, bottom = self.qubits.bounds(patch)
        return tuple(
            self.loc.get_qubit(x + dx, y + dy)
            if dx in sides and left <= x + dx <= right and top <= y + dy <= bottom
            else None
            for dx, dy in self.get_order(pauli, ancilla)
        )

    def get_order(self, pauli: str, ancilla: int):
        return NZ_ORDER[pauli]

    def get_ancilla(self, patch, x: int, y: int):
        if patch == self.separate_patches[1] and x == self.seam:
            return self.loc.boundary_ancillas.get((x, y))
        return self.loc.get_qubit(x, y)

    def get_seam_x_checks(self):
        right = self.qubits.right(self.separate_patches[0])
        left = self.qubits.left(self.separate_patches[1])
        checks = []
        for check in self.checks:
            columns = [self.loc.get_location(q)[0] for q in check.support]
            in_one_patch = max(columns) <= right or min(columns) >= left
            if check.pauli == "X" and not in_one_patch:
                checks.append(check)
        return checks

    def get_bridge_data(self):
        return [
            q
            for q in sorted(self.loc.data_qubits)
            if self.loc.get_location(q)[0] in self.qubits.bridge_columns
        ]

    def append_bridge_measurement(self, circuit: stim.Circuit, log_number: int):
        bridge = self.get_bridge_data()
        top = self.qubits.top(self.merged_patch)
        self.append_gate(circuit, "M", bridge)
        self.measured_checks = [Check(q, "Z", (q,)) for q in bridge]
        for check in self.measured_checks:
            self.add_check_record(check.ancilla)
        for check in self.measured_checks:
            if self.loc.get_location(check.ancilla)[1] == top:
                (target_rec,) = self.get_check_recs(check, 0)
                self.append_observable(circuit, target_rec, log_number)

    def append_round(self, circuit: stim.Circuit, previous: list = None):
        if previous is None:
            previous = self.checks
        self.append_reset(circuit)
        circuit.append("TICK")
        hadamard_before, layers, hadamard_after = self.make_round_gates()
        self.append_gate_layers(circuit, hadamard_before, layers, hadamard_after)
        self.partner_byproducts = self.get_partner_byproducts(layers, hadamard_after)
        self.append_measurement(
            circuit, [q for check in self.checks for q in check.outcome_qubits]
        )
        self.record.t += 1
        self.append_check_detector(circuit, previous)

    def make_round_gates(self):
        hadamard_before, hadamard_after = [], []
        layers = [[] for _ in range(4)]
        for check in self.checks:
            if check.link == BELL_PAIR:
                assert check.data[0] is None and check.partner_data[0] is None
                hadamard_before.append(check.ancilla)
                layers[0] += [check.ancilla, check.partner]
                if check.pauli == "X":
                    hadamard_after += check.qubits
            elif check.link == BELL_MEASUREMENT:
                layer = BELL_MEASUREMENT_LAYER[check.pauli]
                later_data = check.data[layer:] + check.partner_data[layer:]
                assert all(q is None for q in later_data)
                if check.pauli == "X":
                    hadamard_before += check.qubits
                    layers[layer] += [check.ancilla, check.partner]
                    hadamard_after.append(check.ancilla)
                else:
                    layers[layer] += [check.partner, check.ancilla]
                    hadamard_after.append(check.partner)
            elif check.pauli == "X":
                hadamard_before.append(check.ancilla)
                hadamard_after.append(check.ancilla)
            for ancilla, layer_data in (
                (check.ancilla, check.data),
                (check.partner, check.partner_data),
            ):
                for layer, data in zip(layers, layer_data):
                    if data is None:
                        continue
                    if check.pauli == "X":
                        layer += [ancilla, data]
                    else:
                        layer += [data, ancilla]
        return hadamard_before, layers, hadamard_after

    def get_partner_byproducts(
        self, layers: list[list[int]], hadamard_after: list[int]
    ):
        rest = self.get_remaining_gates(layers, hadamard_after)
        byproducts = []
        for check in self.checks:
            if check.link == BELL_MEASUREMENT:
                byproduct = self.propagate(check.pauli, check.partner, rest)
                byproduct[check.partner] = "I"
                byproducts.append((check.partner, byproduct))
        return byproducts

    def append_mpp_round(self, circuit: stim.Circuit):
        for check in self.checks:
            self.append_mpp(circuit, check.pauli, sorted(check.support))
            self.add_check_record(check.ancilla)
        self.record.t += 1

    def append_measurement(self, circuit: stim.Circuit, qubit_list: list[int]):
        self.append_feedback_measurement(circuit, self.partner_byproducts)
        for qubit_index in qubit_list:
            self.add_check_record(qubit_index)
        self.append_gate(circuit, "M", qubit_list)

    def append_reset(self, circuit: stim.Circuit):
        qubit_list = [q for check in self.checks for q in check.qubits]
        self.append_gate(circuit, "R", qubit_list)

    def add_check_record(self, ancilla: int):
        self.record.add_record("ancilla", ancilla, self.record.t)

    def get_check_recs(self, check: Check, time_step: int):
        t = self.record.t + time_step
        return [self.record.get_record(("ancilla", q, t)) for q in check.outcome_qubits]

    def get_started_checks(self, data: list[int]):
        for qubit_index in data:
            self.record.add_known_zero("ancilla", qubit_index, self.record.t - 1)
        return [Check(qubit_index, "Z", (qubit_index,)) for qubit_index in data]

    def append_check_detector(self, circuit: stim.Circuit, previous: list):
        for pauli, enabled in (("X", self.x_detector), ("Z", self.z_detector)):
            if not enabled:
                continue
            current = self.checks + self.measured_checks
            new = [check for check in current if check.pauli == pauli]
            old = [check for check in previous if check.pauli == pauli]
            for check in new:
                parts = [other for other in old if other.support <= check.support]
                if self.is_product(check, parts):
                    target_rec = self.get_check_recs(check, -1)
                    for part in parts:
                        target_rec += self.get_check_recs(part, -2)
                    self.append_detector(circuit, target_rec)
            for check in old:
                parts = [other for other in new if other.support < check.support]
                if self.is_product(check, parts):
                    target_rec = []
                    for part in parts:
                        target_rec += self.get_check_recs(part, -1)
                    target_rec += self.get_check_recs(check, -2)
                    self.append_detector(circuit, target_rec)

    @staticmethod
    def is_product(check: Check, parts: list):
        qubits = [q for part in parts for q in part.support]
        return len(qubits) == len(set(qubits)) and set(qubits) == check.support

    def append_seam_observable(self, circuit: stim.Circuit, log_number: int):
        for check in self.get_seam_x_checks():
            for target_rec in self.get_check_recs(check, -1):
                self.append_observable(circuit, target_rec, log_number)
