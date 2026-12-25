"""A surface: squares glued along their sides, as listed in surfaces/<name>.toml."""

import functools
import tomllib
from pathlib import Path

from ._surface_model import Model

SURFACES_DIR = Path(__file__).parent / "surfaces"
SURFACE_NAMES = sorted(path.stem for path in SURFACES_DIR.glob("*.toml"))
# the sides 1, 2, 3, 4 of a square: the way out of it and the way along the side
SIDE_DIR = {0: (-1, 0), 1: (0, -1), 2: (1, 0), 3: (0, 1)}
SIDE_TANGENT = {0: (0, -1), 1: (1, 0), 2: (0, 1), 3: (-1, 0)}


def dot(u, v):
    return u[0] * v[0] + u[1] * v[1]


class Surface:
    def __init__(self, name):
        with open(SURFACES_DIR / f"{name}.toml", "rb") as f:
            props = tomllib.load(f)
        tiling, layout = props["tiling"], props["layout"]
        self.name, self.N = name, tiling["squares"]
        self.vertex_degree = tiling["vertex_degree"]
        self.pairs = [((k, s), (k2, s2)) for k, s, k2, s2 in tiling["pairs"]]
        self.glue = {}
        for a, b in self.pairs:
            self.glue[a], self.glue[b] = b, a
        assert len(self.glue) == 4 * self.N, "every side must be glued exactly once"
        self.gap, self.boxes = layout["gap"], layout["boxes"]
        self.model = Model() if "model" in props else None
        self.logical_z = props["observables"]["logical_z"]
        self.flow_start = props["circuit"]["flow_start"]

    def origin(self, k, L, gap):
        column, row = self.boxes[k]
        pitch = 2 * L + gap
        return column * pitch, row * pitch

    @staticmethod
    def side_points(s, L):
        ts = range(L + 1)
        if s == 1:
            return [(0, L - t) for t in ts]
        if s == 2:
            return [(t, 0) for t in ts]
        if s == 3:
            return [(L, t) for t in ts]
        return [(L - t, L) for t in ts]

    def sites(self, L):
        # the grid points of the squares, the glued ones collected in one class
        parent = {
            (k, i, j): (k, i, j)
            for k in range(self.N)
            for i in range(L + 1)
            for j in range(L + 1)
        }

        def find(a):
            while parent[a] != a:
                parent[a] = parent[parent[a]]
                a = parent[a]
            return a

        for (k, s), (k2, s2) in self.pairs:
            points = self.side_points(s, L)
            points2 = reversed(self.side_points(s2, L))
            for p, p2 in zip(points, points2):
                parent[find((k, *p))] = find((k2, *p2))
        classes = {}
        for a in sorted(parent):
            classes.setdefault(find(a), []).append(a)
        return sorted(classes.values())

    def step(self, cell, direction, L):
        # the cell next to this one, which may be in the square glued to this side
        k, a, b = cell
        a2, b2 = a + direction[0], b + direction[1]
        if 0 <= a2 < L and 0 <= b2 < L:
            return (k, a2, b2)
        if a2 < 0:
            s, t = 1, L - 1 - b
        elif a2 >= L:
            s, t = 3, b
        elif b2 < 0:
            s, t = 2, a
        else:
            s, t = 4, L - 1 - a
        k2, s2 = self.glue[(k, s)]
        t2 = L - 1 - t
        if s2 == 1:
            return (k2, 0, L - 1 - t2)
        if s2 == 2:
            return (k2, t2, 0)
        if s2 == 3:
            return (k2, L - 1, t2)
        return (k2, L - 1 - t2, L - 1)

    def _propagate(self, first, across, what):
        # give square 0 the value first and carry it over every seam
        value = {0: first}
        queue = [0]
        while queue:
            k = queue.pop()
            for s in range(1, 5):
                k2, s2 = self.glue[(k, s)]
                want = across(value[k], s - 1, s2 - 1)
                if k2 not in value:
                    value[k2] = want
                    queue.append(k2)
                elif value[k2] != want:
                    raise ValueError(f"no consistent {what}: conflict at square {k2}")
        assert len(value) == self.N, "the surface is not connected"
        return [value[k] for k in range(self.N)]

    def _flow(self, start):
        def across(side_of_flow, side, side2):
            return (side2 + side_of_flow - side + 2) % 4

        return self._propagate(start, across, "flow")

    def mirrored_drifts(self, start):
        def mirrored(v, side, side2):
            across, along = dot(v, SIDE_DIR[side]), dot(v, SIDE_TANGENT[side])
            n, t = SIDE_DIR[side2], SIDE_TANGENT[side2]
            return (across * n[0] - along * t[0], across * n[1] - along * t[1])

        def across(drifts, side, side2):
            return tuple(mirrored(v, side, side2) for v in drifts)

        first = (SIDE_DIR[start], SIDE_DIR[start ^ 1])
        return self._propagate(first, across, "mirrored drift")

    @functools.cached_property
    def traversable(self):
        # the tiles can drift straight on across every seam
        try:
            self._flow(0)
            return True
        except ValueError:
            return False

    @functools.cache
    def flow(self, start):
        # the side of each square that the Z tiles drift to
        if self.traversable:
            return self._flow(start)
        side_of = {direction: side for side, direction in SIDE_DIR.items()}
        return [side_of[z_drift] for z_drift, _ in self.mirrored_drifts(start)]

    @functools.cache
    def flow_dirs(self, start):
        # the drift directions (of the Z tiles, of the X tiles) in each square
        if not self.traversable:
            return self.mirrored_drifts(start)
        return [(SIDE_DIR[s], SIDE_DIR[(s + 1) % 4]) for s in self.flow(start)]

    def logical_z_cells(self, L):
        # name -> the cells of this logical Z: the middle line of its squares
        m = (L - 1) // 2
        logicals = {}
        for name, entry in self.logical_z.items():
            sides = self.flow(entry["flow"])
            logicals[name] = [
                (k, t, m) if sides[k] in (0, 2) else (k, m, t)
                for k in entry["squares"]
                for t in range(L)
            ]
        return logicals


@functools.cache
def get_surface(name):
    if name not in SURFACE_NAMES:
        raise SystemExit(
            f"unknown surface {name!r}; choose one of: {', '.join(SURFACE_NAMES)}"
        )
    return Surface(name)
