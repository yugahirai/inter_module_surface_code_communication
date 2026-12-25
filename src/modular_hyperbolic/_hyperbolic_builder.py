import stim

from ._hyperbolic_alloc import (
    ancilla_sites,
    cells_around,
    data_qubit_coords,
    grid_point,
    is_vertex,
    is_vertex_corner,
    site_type,
)
from ._noiseless_ends import ROUNDS_AFTER, ROUNDS_BEFORE, with_noiseless_ends

DEFAULT_SCHEDULE = "Z2Z_X2X"
OPPOSITE = {"up": "down", "left": "right"}
SECOND_CELL = {"up": "ur", "left": "ll"}


class HyperbolicBuilder:
    SCHEDULES = (DEFAULT_SCHEDULE, "zigzag")

    def __init__(
        self, surface, L, rounds, schedule, gap, placement, flow_start, manual_detectors
    ):
        self.L, self.gap, self.surface = L, gap, surface
        self.schedule, self.placement = schedule, placement
        self.flow_start = flow_start
        self.rounds = rounds
        self.flow_dirs = surface.flow_dirs(flow_start)

        self.cells = [
            (k, a, b) for k in range(surface.N) for a in range(L) for b in range(L)
        ]
        self.n_data = len(self.cells)
        self.q = {cell: n for n, cell in enumerate(self.cells)}
        flat = data_qubit_coords(L, gap, surface)
        self.coords = {n: flat[k][a * L + b] for n, (k, a, b) in enumerate(self.cells)}
        self.index_of = {xy: n for n, xy in self.coords.items()}
        self.module_of = {n: k for n, (k, _, _) in enumerate(self.cells)}
        self.sites = []
        for cls in self._ancilla_sites():
            self.add_ancilla(cls)
        self._setup_slots()

        self.circuit = stim.Circuit()
        self.record = {}
        self.round_end = []
        self.n_meas = 0
        self.n_det = 0
        self.manual = [list(terms) for terms in manual_detectors]
        self.manual_ids = {}

    def _ancilla_sites(self):
        sites = ancilla_sites(self.L, self.surface, self.placement, self.flow_start)
        return [cls for cls in sites if not is_vertex_corner(cls, self.L)]

    def add_ancilla(self, cls):
        s = len(self.sites)
        n = self.anc(s)
        self.sites.append(cls)
        self.coords[n] = grid_point(*cls[0], self.L, self.gap, self.surface)
        self.index_of[self.coords[n]] = n
        self.module_of[n] = cls[0][0]
        return s

    def _setup_slots(self):
        self.slot = {s: self._classify(cls) for s, cls in enumerate(self.sites)}
        self.vertex_groups = self._vertex_subslots()
        self.sub_slots = {u for group in self.vertex_groups for u in group["subs"]}
        self.slot_with = {
            side: {frozenset(v[side]): s for s, v in self.slot.items() if v[side]}
            for side in ("down", "right")
        }
        self.x_sites = [s for s, v in self.slot.items() if v["kind"] == "X"]
        self.z_sites = [s for s, v in self.slot.items() if v["kind"] == "Z"]

    def _classify(self, cls):
        up, down, left, right = [], [], [], []
        for k, i, j in cls:
            (di, dj), (ri, rj) = self.flow_dirs[k]
            for a, b in cells_around(i, j, self.L):
                ox, oy = a + 0.5 - i, b + 0.5 - j
                cell = (k, a, b)
                (down if ox * di + oy * dj > 0 else up).append(cell)
                (right if ox * ri + oy * rj > 0 else left).append(cell)
        pairs = (up, down, left, right)
        assert all(len(pair) == 2 for pair in pairs), (cls, *pairs)
        ul = next(c for c in up if c in left)
        return dict(
            kind=site_type(cls[0][1], cls[0][2]),
            up=up,
            down=down,
            left=left,
            right=right,
            ul=ul,
            ur=next(c for c in up if c != ul),
            ll=next(c for c in left if c != ul),
        )

    def _vertex_subslots(self):
        L = self.L
        groups = []
        for cls in self.surface.sites(L):
            if not is_vertex(cls):
                continue
            vertex_cells = {(k, min(i, L - 1), min(j, L - 1)) for k, i, j in cls}
            spokes = {}
            for s, slot in self.slot.items():
                for side in ("up", "down", "left", "right"):
                    if set(slot[side]) <= vertex_cells:
                        spokes[frozenset(slot[side])] = (s, side)

            def pairs_on(side):
                return [pair for pair, (_, sd) in spokes.items() if sd == side]

            def slots_on(side):
                return [s for s, sd in spokes.values() if sd == side]

            kind = site_type(cls[0][1], cls[0][2])
            subs = []
            for upper in pairs_on("down"):
                for left in pairs_on("right"):
                    shared = upper & left
                    if len(shared) != 1:
                        continue
                    (ul,) = shared
                    k, a, b = ul
                    corner = (k, 0 if a == 0 else L, 0 if b == 0 else L)
                    host = self.add_ancilla([corner])
                    self.slot[host] = dict(
                        kind=kind,
                        up=list(upper),
                        down=[],
                        left=list(left),
                        right=[],
                        ul=ul,
                        ur=next(iter(upper - shared)),
                        ll=next(iter(left - shared)),
                    )
                    subs.append(host)
            assert len(subs) == len(cls) // 4, (cls, subs)
            groups.append(
                dict(kind=kind, subs=subs, up=slots_on("up"), left=slots_on("left"))
            )
        return groups

    def anc(self, s):
        return self.n_data + s

    def index(self, key):
        return self.anc(key) if isinstance(key, int) else self.q[key]

    def step(self, cell, direction):
        return self.surface.step(cell, direction, self.L)

    def rec(self, key):
        return stim.target_rec(self.record[key] - self.n_meas)

    def tick(self):
        self.circuit.append("TICK")

    def gate(self, name, keys):
        if keys:
            self.circuit.append(name, [self.index(key) for key in keys])

    def measure(self, keys, t):
        self.gate("M", keys)
        for key in keys:
            self.record[(key, t)] = self.n_meas
            self.n_meas += 1

    def cx_layer(self, pairs):
        qubits = [q for pair in pairs for q in pair]
        assert len(set(qubits)) == len(qubits), "a qubit is used twice in one layer"
        self.circuit.append("CX", qubits)
        self.tick()

    def end_round(self, r, measured, in_x, restarted=None, restarted_in_x=None):
        self.gate("H", in_x)
        self.tick()
        self.measure(measured, r)
        self.round_end.append((len(self.circuit), self.n_meas))
        if r < self.rounds - 1:
            self.tick()
            self.gate("R", measured if restarted is None else restarted)
            self.tick()
            self.gate("H", in_x if restarted_in_x is None else restarted_in_x)

    def detector(self, keys, qubit, t):
        coords = (*self.coords[qubit], t)
        self.circuit.append("DETECTOR", [self.rec(key) for key in keys], coords)
        self.n_det += 1

    def qubit(self, q):
        if not isinstance(q, (tuple, list)):
            return int(q)
        if tuple(q) not in self.index_of:
            raise KeyError(
                f"no qubit at coordinate {tuple(q)}; see the qubit map of "
                "draw_surface.py modules"
            )
        return self.index_of[tuple(q)]

    def _manual_key(self, q, t):
        n = self.qubit(q)
        if n < self.n_data:
            return (self.cells[n], t)
        site = n - self.n_data
        if (site, t) not in self.record:
            raise KeyError(f"ancilla {n} (site {site}) has no measurement in round {t}")
        return (site, t)

    def manual_detectors_for(self, r):
        for terms in self.manual:
            if max(t for _, t in terms) + ROUNDS_BEFORE != r:
                continue
            keys = [self._manual_key(q, t + ROUNDS_BEFORE) for q, t in terms]
            name = tuple(
                (tuple(q) if isinstance(q, (tuple, list)) else q, t) for q, t in terms
            )
            self.manual_ids[name] = self.n_det
            self.detector(keys, self.qubit(terms[0][0]), r)

    def roles(self, r):
        if r % 2 == 0:
            return self.x_sites, self.z_sites
        return self.z_sites, self.x_sites

    def pairs(self, r):
        if self.schedule.startswith("zigzag") and r % 2 == 0:
            return "left", "up"
        return "up", "left"

    def helpers_of(self, sites):
        return []

    def starts_in_plus(self):
        A, B = self.roles(0)
        return A + self.helpers_of(B)

    def walked_from(self, s, pair):
        facing = frozenset(self.slot[s][pair])
        return self.slot_with[OPPOSITE[pair]].get(facing)

    def coupler(self, s, name):
        return self.anc(s)

    def onto(self, sites, name):
        return [(self.coupler(s, name), self.q[self.slot[s][name]]) for s in sites]

    def from_(self, sites, name):
        return [(self.q[self.slot[s][name]], self.coupler(s, name)) for s in sites]

    def cnot_layers(self, A, B, zz, xx):
        zz_cell, xx_cell = SECOND_CELL[zz], SECOND_CELL[xx]
        self.cx_layer(self.onto(A, "ul") + self.from_(B, "ul"))
        self.cx_layer(self.onto(A, xx_cell) + self.from_(B, zz_cell))
        self.cx_layer(self.onto(B, xx_cell) + self.from_(A, zz_cell))
        self.cx_layer(self.onto(B, "ul") + self.from_(A, "ul"))

    def syndrome_round(self, r):
        A, B = self.roles(r)
        zz, xx = self.pairs(r)
        self.tick()
        self.cnot_layers(A, B, zz, xx)
        self.end_round(r, A + B, B)
        self._round_detectors(r, A, B, zz, xx)
        self.manual_detectors_for(r)

    def _round_detectors(self, r, A, B, zz, xx):
        if r == 0:
            for s in A:
                if self.walked_from(s, zz) is not None or s in self.sub_slots:
                    self.detector([(s, 0)], self.anc(s), 0)
            for group in self.vertex_groups:
                ring = group[zz]
                if ring[0] in A:
                    self.detector([(s, 0) for s in ring], self.anc(ring[0]), 0)
            return

        for sites, pair in ((A, zz), (B, xx)):
            for s in sites:
                prev = self.walked_from(s, pair)
                if prev is not None:
                    self.detector([(s, r), (prev, r - 1)], self.anc(s), r)
        for group in self.vertex_groups:
            subs = group["subs"]
            earlier = [(u, r - 1) for u in subs]
            for sites, pair in ((A, zz), (B, xx)):
                ring = group[pair]
                if ring[0] in sites:
                    now = [(s, r) for s in ring]
                    self.detector(now + earlier, self.anc(subs[0]), r)

    def build(self):
        # the circuit with the logical Z and X of the surface as observables
        kept = self.rounds
        self.rounds = ROUNDS_BEFORE + kept + ROUNDS_AFTER
        raw = self._raw_circuit()
        self.rounds = kept
        self.circuit, new_id = with_noiseless_ends(self, raw)
        self.manual_ids = {name: new_id[d] for name, d in self.manual_ids.items()}
        return self.circuit

    def _raw_circuit(self):
        for n in range(len(self.coords)):
            self.circuit.append("QUBIT_COORDS", [n], self.coords[n])
        A, B = self.roles(0)
        self.gate("R", self.cells + A + B + self.helpers_of(A + B))
        self.tick()
        self.gate("H", self.starts_in_plus())
        for r in range(self.rounds):
            self.syndrome_round(r)
        return self.circuit
