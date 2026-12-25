from ._hyperbolic_alloc import ancilla_sites, site_type
from ._hyperbolic_builder import DEFAULT_SCHEDULE, HyperbolicBuilder
from ._surfaces import SIDE_DIR, dot

ZIGZAG = "zigzag"
SLOT_CELLS = {"ul": (-1, -1), "ur": (0, -1), "ll": (-1, 0)}


def quarter_turned(dirs):
    return [((xi, xj), (-zi, -zj)) for (zi, zj), (xi, xj) in dirs]


def mirrored_drift(dirs, k, side):
    z_dir, _ = dirs[k]
    return "z" if dot(z_dir, SIDE_DIR[side - 1]) else "x"


def controls_from(dirs, k, side):
    z_dir, x_dir = dirs[k]
    sense = z_dir[0] * x_dir[1] - z_dir[1] * x_dir[0]
    return (sense > 0) == (mirrored_drift(dirs, k, side) == "x")


class Drift:
    def __init__(self, builder, dirs, control_dirs=None):
        self.L, self.surface = builder.L, builder.surface
        self.kind, self.dirs = builder.kind, dirs
        self.control_dirs = dirs if control_dirs is None else control_dirs
        L, point = self.L, builder.point
        self.xz = [self.coords_of(p) for p in point]
        self.active = [xz != (0, 0) for xz in self.xz]
        at_xz = {
            (p[0], *xz): s
            for s, (p, xz) in enumerate(zip(point, self.xz))
            if self.active[s]
        }

        cell_at = {
            (cell[0], *self.coords_of(cell, L - 1)): cell for cell in builder.cells
        }
        self.couplers = {name: {} for name in SLOT_CELLS}
        for (k, x, z), s in at_xz.items():
            for name, (dx, dz) in SLOT_CELLS.items():
                cell = cell_at.get((k, x + dx, z + dz))
                if cell is not None:
                    self.couplers[name][s] = builder.q[cell]

        self.links = self._seam_links({p: s for s, p in enumerate(point)})
        self._bases = {}
        self.checks = [self._check(cls, at_xz) for cls in self.surface.sites(L)]

    def _check(self, cls, at_xz):
        at = [(k, *self.coords_of((k, i, j))) for k, i, j in cls]

        def found(keys):
            return {at_xz[key] for key in keys if key in at_xz}

        own = found(at)
        next_x = found((k, x + 1, z) for k, x, z in at)
        next_z = found((k, x, z + 1) for k, x, z in at)
        x_on_side = found((k, x + 1, z) for k, x, z in at if z == 0)
        z_on_side = found((k, x, z + 1) for k, x, z in at if x == 0)
        return dict(
            kind=site_type(cls[0][1], cls[0][2]),
            reads={"Z": sorted(own | next_z), "X": sorted(own | next_x)},
            handed={
                "Z": sorted(own | next_x | z_on_side),
                "X": sorted(own | next_z | x_on_side),
            },
        )

    def coords_of(self, key, size=None):
        size = self.L if size is None else size
        k, *ij = key
        z_dir, x_dir = self.dirs[k]

        def along(d):
            return dot(d, ij) + (size if sum(d) < 0 else 0)

        return along(x_dir), along(z_dir)

    def _seam_links(self, site_at):
        L, links = self.L, []
        for (k, s), (k2, s2) in self.surface.pairs:
            mirrored = mirrored_drift(self.dirs, k, s)
            from_k = controls_from(self.control_dirs, k, s)
            unlinked_corner = (0, L) if mirrored == "z" else (L, 0)
            points = self.surface.side_points(s, L)
            points2 = reversed(self.surface.side_points(s2, L))
            for p, p2 in zip(points, points2):
                xz = self.coords_of((k, *p))
                assert xz == self.coords_of((k2, *p2)), (
                    "glued points must have the same drift coordinates"
                )
                if xz in ((0, 0), unlinked_corner):
                    continue
                pair = site_at[(k, *p)], site_at[(k2, *p2)]
                links.append((*(pair if from_k else pair[::-1]), mirrored))
        return links

    def seam_layers(self, a_kind):
        pre, post = [], []
        for control, target, mirrored in self.links:
            is_a = self.kind[control] == a_kind
            (pre if is_a == (mirrored == "z") else post).append((control, target))
        return pre, post

    def bases(self, a_kind):
        if a_kind not in self._bases:
            start, end = [], []
            for kind, (x, z) in zip(self.kind, self.xz):
                is_a = kind == a_kind
                start.append("X" if z == 0 or (is_a and x > 0) else "Z")
                end.append("X" if z == 0 or (not is_a and x > 0) else "Z")
            pre, post = self.seam_layers(a_kind)
            for links, basis in ((pre, start), (post, end)):
                for control, target in links:
                    basis[control], basis[target] = "X", "Z"
            self._bases[a_kind] = start, end
        return self._bases[a_kind]


class NonTraversableBuilder(HyperbolicBuilder):
    SCHEDULES = (DEFAULT_SCHEDULE, ZIGZAG)

    def _ancilla_sites(self):
        return ancilla_sites(
            self.L,
            self.surface,
            self.placement,
            self.flow_start,
            source_ancilla=self.schedule == ZIGZAG,
        )

    def _setup_slots(self):
        self.point = [cls[0] for cls in self.sites]
        self.kind = [site_type(i, j) for _, i, j in self.point]
        self.x_sites = [s for s, kind in enumerate(self.kind) if kind == "X"]
        self.z_sites = [s for s, kind in enumerate(self.kind) if kind == "Z"]
        self.drifts = [Drift(self, self.flow_dirs)]
        if self.schedule == ZIGZAG:
            turned = quarter_turned(self.flow_dirs)
            self.drifts.append(Drift(self, turned, self.flow_dirs))

    def drift(self, r):
        return self.drifts[r % len(self.drifts)]

    @staticmethod
    def a_kind(r):
        return "X" if r % 2 == 0 else "Z"

    def bases(self, r):
        return self.drift(r).bases(self.a_kind(r))

    def roles(self, r):
        A, B = super().roles(r)
        active = self.drift(r).active
        return [s for s in A if active[s]], [s for s in B if active[s]]

    def starts_in(self, r):
        A, B = self.roles(r)
        start, _ = self.bases(r)
        return [s for s in A + B if start[s] == "X"]

    def starts_in_plus(self):
        return self.starts_in(0)

    def syndrome_round(self, r):
        A, B = self.roles(r)
        drift, anc = self.drift(r), self.anc
        pre, post = drift.seam_layers(self.a_kind(r))
        _, end = self.bases(r)

        def onto(sites, name):
            cell = drift.couplers[name]
            return [(anc(s), cell[s]) for s in sites if s in cell]

        def from_(sites, name):
            return [pair[::-1] for pair in onto(sites, name)]

        def linked(links):
            return [(anc(control), anc(target)) for control, target in links]

        self.tick()
        self.cx_layer(linked(pre))
        self.cx_layer(onto(A, "ul") + from_(B, "ul"))
        self.cx_layer(onto(A, "ll") + from_(B, "ur"))
        self.cx_layer(onto(B, "ll") + from_(A, "ur"))
        self.cx_layer(onto(B, "ul") + from_(A, "ul"))
        self.cx_layer(linked(post))

        restarted = A + B
        if len(self.drifts) > 1:
            next_A, next_B = self.roles(r + 1)
            restarted = next_A + next_B
        in_x = [s for s in A + B if end[s] == "X"]
        self.end_round(r, A + B, in_x, restarted, self.starts_in(r + 1))

        for n, check in enumerate(drift.checks):
            basis = "X" if check["kind"] == self.a_kind(r) else "Z"
            if r == 0 and basis == "X":
                continue
            now = [(s, r) for s in check["reads"][basis] if end[s] == basis]
            before = self._handed_over(n, basis, r - 1) if r else []
            self.detector(now + before, anc(now[0][0]), r)
        self.manual_detectors_for(r)

    def _handed_over(self, n, basis, r):
        _, end = self.bases(r)
        handed = self.drift(r).checks[n]["handed"][basis]
        return [(s, r) for s in handed if end[s] == basis]
