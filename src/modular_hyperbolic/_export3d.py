import itertools
import math

import plotly.graph_objects as go

from intermodule_ls.circuit_builder._paths import FIGS_DIR

from ._export3js import write_threejs
from ._hyperbolic_alloc import is_vertex, is_vertex_corner, site_type

COLOR = {"X": "#FF4040", "Z": "#4DA6FF", "mixed": "#9467bd", "logical": "#2CA02C"}
QUBIT_COLOR = {"data": "#111111", "ancilla": "#8c8c8c"}
QUBIT_SYMBOL = {"data": "circle", "ancilla": "square"}
GREY_SCALE = [[0, "#e6e6e6"], [1, "#e6e6e6"]]
FLAT = dict(ambient=1.0, diffuse=0.0, specular=0.0, roughness=1.0, fresnel=0.0)
SOFT = dict(ambient=0.85, diffuse=0.35, specular=0.0, roughness=1.0, fresnel=0.0)
DIRECTIONS = ((1, 0), (-1, 0), (0, 1), (0, -1))
THREEJS_LIFT = {"X": 0.0005, "Z": 0.001, "mixed": 0.0015, "logical": 0.002}
PLOTLY_LIFT = {"X": 0.012, "Z": 0.015, "mixed": 0.018, "logical": 0.021}


class Region:
    def __init__(self):
        self.verts, self.vert_labels, self.faces = [], [], []
        self.lines, self.dots, self.dot_labels = [], [], []

    def add_mesh(self, verts, faces, label):
        base = len(self.verts)
        self.verts += verts
        self.vert_labels += [label] * len(verts)
        self.faces += [(base + a, base + b, base + c) for a, b, c in faces]

    def add_dot(self, point, label):
        self.dots.append(point)
        self.dot_labels.append(label)


def detecting_regions(circuit, tick):
    regions = circuit.detecting_regions(
        ticks=[tick], ignore_anticommutation_errors=True
    )
    for target, per_tick in regions.items():
        pauli_string = per_tick[tick]
        paulis = {
            q: "IXYZ"[pauli_string[q]]
            for q in range(len(pauli_string))
            if pauli_string[q]
        }
        if target.is_logical_observable_id():
            kind, tag = "logical", f"L{target.val}"
        else:
            kinds = set(paulis.values())
            kind = kinds.pop() if len(kinds) == 1 else "mixed"
            tag = f"D{target.val}"
        yield kind, tag, paulis


def subdivided_triangle(n, point):
    verts = [point(i / n, j / n) for i in range(n + 1) for j in range(n + 1 - i)]

    def index(i, j):
        return sum(n + 1 - row for row in range(i)) + j

    faces = []
    for i in range(n):
        for j in range(n - i):
            faces.append((index(i, j), index(i + 1, j), index(i, j + 1)))
            if j < n - i - 1:
                faces.append((index(i + 1, j), index(i + 1, j + 1), index(i, j + 1)))
    return verts, faces


def polylines(points):
    lines, line = [], []
    for p in points:
        if p is None:
            if line:
                lines.append(line)
            line = []
        else:
            line.append(list(p))
    if line:
        lines.append(line)
    return lines


def xyz_columns(points):
    return zip(*[p or (None, None, None) for p in points])


def surface_trace(rows, **style):
    return go.Surface(
        x=[[p[0] for p in row] for row in rows],
        y=[[p[1] for p in row] for row in rows],
        z=[[p[2] for p in row] for row in rows],
        colorscale=GREY_SCALE,
        showscale=False,
        hoverinfo="skip",
        **style,
    )


def model_surface_traces(patches):
    return [
        surface_trace(
            rows,
            lighting=SOFT,
            name="surface",
            showlegend=(k == 0),
            legendgroup="surface",
        )
        for k, (_, _, rows) in enumerate(patches)
    ]


def line_trace(points, color, width, **style):
    xs, ys, zs = xyz_columns(points)
    line = dict(color=color, width=width)
    return go.Scatter3d(
        x=xs, y=ys, z=zs, mode="lines", line=line, hoverinfo="skip", **style
    )


def marker_trace(points, labels, marker, **style):
    xs, ys, zs = zip(*points)
    return go.Scatter3d(
        x=xs,
        y=ys,
        z=zs,
        mode="markers",
        marker=marker,
        text=labels,
        hoverinfo="text",
        **style,
    )


def qubit_trace(kind, points, labels, size):
    marker = dict(color=QUBIT_COLOR[kind], size=size, symbol=QUBIT_SYMBOL[kind])
    return marker_trace(points, labels, marker, name=f"{kind} qubit")


def region_traces(regions, line_width, dot_size):
    traces = []
    for kind, region in regions.items():
        name = "logical observable" if kind == "logical" else f"{kind} detector"
        color = COLOR[kind]
        legend = dict(name=name, legendgroup=kind)
        shown = False
        if region.verts:
            xs, ys, zs = zip(*region.verts)
            i, j, k = zip(*region.faces)
            mesh = go.Mesh3d(
                x=xs,
                y=ys,
                z=zs,
                i=i,
                j=j,
                k=k,
                color=color,
                flatshading=True,
                lighting=FLAT,
                hovertext=region.vert_labels,
                hoverinfo="text",
                showlegend=True,
                **legend,
            )
            traces.append(mesh)
            shown = True
        if region.lines:
            traces.append(
                line_trace(
                    region.lines, color, line_width, showlegend=not shown, **legend
                )
            )
            shown = True
        if region.dots:
            marker = dict(color=color, size=dot_size)
            traces.append(
                marker_trace(
                    region.dots,
                    region.dot_labels,
                    marker,
                    showlegend=not shown,
                    **legend,
                )
            )
    return traces


def rounded(value, digits=4):
    if isinstance(value, (list, tuple)):
        return [rounded(item, digits) for item in value]
    return round(value, digits) if isinstance(value, float) else value


def write_plotly(path, traces, title, eye):
    fig = go.Figure(traces)
    fig.update_layout(
        title=title,
        scene=dict(
            aspectmode="data",
            xaxis_visible=False,
            yaxis_visible=False,
            zaxis_visible=False,
            camera=dict(eye=dict(zip("xyz", eye))),
        ),
        margin=dict(l=0, r=0, t=40, b=0),
    )
    for trace in fig.data:
        for axis in ("x", "y", "z"):
            values = getattr(trace, axis, None)
            if values is not None:
                setattr(trace, axis, rounded(list(values)))
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.write_html(path, include_plotlyjs="cdn")
    return path


def surface_patches(surface):
    model = surface.model
    patches, edges = [], []
    for k in range(surface.N):
        gx, gy = model.surface_grid(k)
        rows = [[model.square_point(k, x, y) for x in gx] for y in gy]
        patches.append((gx, gy, rows))
        for xs, ys in (
            (gx, [0.0] * len(gx)),
            (gx, [1.0] * len(gx)),
            ([0.0] * len(gy), gy),
            ([1.0] * len(gy), gy),
        ):
            for x, y in zip(xs, ys):
                p, n = model.square_point(k, x, y), model.normal(k, x, y)
                edges.append(tuple(a + 0.01 * b for a, b in zip(p, n)))
            edges.append(None)
    return patches, edges


def save_modules_html(L, gap, surface, sites):
    model = surface.model
    patches, edges = surface_patches(surface)
    traces = model_surface_traces(patches)
    traces.append(line_trace(edges, "#333333", 3, name="square edges"))

    data, data_labels = [], []
    for k in range(surface.N):
        for i in range(L):
            for j in range(L):
                index = k * L * L + i * L + j
                data.append(model.lifted(k, i + 0.5, j + 0.5, L, 0.02))
                data_labels.append(f"data {index}: module {k}, cell ({i}, {j})")
    ancillas, ancilla_labels = [], []
    for s, cls in enumerate(sites):
        k, i, j = cls[0]
        label = f"ancilla {surface.N * L * L + s} ({site_type(i, j)}): "
        label += f"module {k}, grid ({i}, {j})"
        if len(cls) > 1:
            label += f", shared by {len(cls)} squares"
        if is_vertex_corner(cls, L):
            label += ", vertex copy"
        ancillas.append(model.site_point(cls, L, 0.02))
        ancilla_labels.append(label)
    traces.append(qubit_trace("data", data, data_labels, 5))
    traces.append(qubit_trace("ancilla", ancillas, ancilla_labels, 5))

    title = (
        f"{surface.name} {{4,8}} surface, L={L}: "
        f"{len(data)} data qubits, {len(ancillas)} ancillas"
    )
    path = FIGS_DIR / f"modules_{surface.name}_L{L}.html"
    return write_plotly(path, traces, title, (1.6, 1.2, 0.8))


class HyperbolicView:
    def __init__(self, builder, fmt):
        self.builder, self.fmt = builder, fmt
        self.model = builder.surface.model
        self.L, self.n_data = builder.L, builder.n_data
        self.lift = THREEJS_LIFT if fmt == "threejs" else PLOTLY_LIFT
        self.frame_lift = 0.012 if fmt == "threejs" else 0.024
        self.regions = {kind: Region() for kind in COLOR}
        self.frames = []
        self._find_plaquettes()
        self._find_vertices()

    def _find_plaquettes(self):
        b, q = self.builder, self.builder.q
        self.adjacent = set()
        for cell in b.cells:
            for d in DIRECTIONS:
                self.adjacent.add(frozenset((q[cell], q[b.step(cell, d)])))
        self.around = {}
        for s, slot in b.slot.items():
            ul, ur, ll = q[slot["ul"]], q[slot["ur"]], q[slot["ll"]]
            if slot["down"]:
                lr = next(c for c in slot["down"] if c in slot["right"])
                self.around[s] = [ul, ur, q[lr], ll]
            else:
                self.around[s] = [ur, ul, ll]
            for c in self.around[s]:
                self.adjacent.add(frozenset((self.n_data + s, c)))

    def _find_vertices(self):
        builder, L = self.builder, self.L
        self.vertices = []
        for cls in builder.surface.sites(L):
            if not is_vertex(cls):
                continue
            members = sorted(cls)
            corner_cells = {(k, min(i, L - 1), min(j, L - 1)) for k, i, j in members}

            def seam_neighbours(cell):
                _, a, b = cell
                dirs = [(-1 if a == 0 else 1, 0), (0, -1 if b == 0 else 1)]
                steps = [builder.step(cell, d) for d in dirs]
                return [c for c in steps if c in corner_cells]

            cycle = [min(corner_cells)]
            while len(cycle) < len(corner_cells):
                new = [c for c in seam_neighbours(cycle[-1]) if c not in cycle]
                if not new:
                    break
                cycle.append(new[0])
            cells = [builder.q[c] for c in cycle]
            ring = {}
            for m, pair in enumerate(self.cyclic_pairs(cells)):
                ring[m] = next(
                    (
                        s
                        for s, around in self.around.items()
                        if len(around) == 4 and set(pair) <= set(around)
                    ),
                    None,
                )
            at = {k: (i, j) for k, i, j in members}
            self.vertices.append(dict(cells=cells, at=at, ring=ring))

    @staticmethod
    def cyclic_pairs(cells):
        return [(cells[m], cells[(m + 1) % len(cells)]) for m in range(len(cells))]

    def consecutive(self, cells):
        return [
            pair
            for pair in self.cyclic_pairs(cells)
            if frozenset(pair) in self.adjacent
        ]

    def pos(self, qubit, lift):
        if qubit < self.n_data:
            k, a, b = self.builder.cells[qubit]
            return self.model.lifted(k, a + 0.5, b + 0.5, self.L, lift)
        return self.model.site_point(self.site(qubit), self.L, lift)

    def site(self, qubit):
        return self.builder.sites[qubit - self.n_data]

    def local(self, qubit, k):
        if qubit < self.n_data:
            k2, a, b = self.builder.cells[qubit]
            return (a + 0.5, b + 0.5) if k2 == k else None
        return next(((i, j) for k2, i, j in self.site(qubit) if k2 == k), None)

    def square_of(self, qubits):
        for k in range(self.builder.surface.N):
            if all(self.local(q, k) is not None for q in qubits):
                return k
        return None

    def seam_point(self, c1, c2):
        b = self.builder
        cell1, cell2 = b.cells[c1], b.cells[c2]
        d1 = next((d for d in DIRECTIONS if b.step(cell1, d) == cell2), None)
        d2 = next((d for d in DIRECTIONS if b.step(cell2, d) == cell1), None)
        if d1 is None or d2 is None:
            return None
        return (
            (cell1[0], (cell1[1] + 0.5 + 0.5 * d1[0], cell1[2] + 0.5 + 0.5 * d1[1])),
            (cell2[0], (cell2[1] + 0.5 + 0.5 * d2[0], cell2[2] + 0.5 + 0.5 * d2[1])),
        )

    def curved_triangle(self, k, A, B, C, h):
        def point(wa, wb):
            wc = 1 - wa - wb
            return self.model.lifted(
                k,
                wc * A[0] + wa * B[0] + wb * C[0],
                wc * A[1] + wa * B[1] + wb * C[1],
                self.L,
                h,
            )

        return subdivided_triangle(self.model.fill_subdivision, point)

    def triangle_pieces(self, triangle, h):
        local = self.local
        k = self.square_of(triangle)
        if k is not None:
            return [self.curved_triangle(k, *(local(q, k) for q in triangle), h)]
        cells = [q for q in triangle if q < self.n_data]
        sites = [q for q in triangle if q >= self.n_data]
        if len(cells) == 2 and len(sites) == 1:
            crossing = self.seam_point(*cells)
            if crossing is not None:
                (k1, m1), (k2, m2) = crossing
                s = sites[0]
                if local(s, k1) is not None and local(s, k2) is not None:
                    return [
                        self.curved_triangle(
                            k1, local(s, k1), local(cells[0], k1), m1, h
                        ),
                        self.curved_triangle(
                            k2, local(s, k2), m2, local(cells[1], k2), h
                        ),
                    ]
        return [([self.pos(q, h) for q in triangle], [(0, 1, 2)])]

    def wedge_pieces(self, vertex, pair, h):
        c1, c2 = pair
        (k1, m1), (k2, m2) = self.seam_point(c1, c2)
        at, local = vertex["at"], self.local
        return [
            self.curved_triangle(k1, at[k1], local(c1, k1), m1, h),
            self.curved_triangle(k2, at[k2], m2, local(c2, k2), h),
        ]

    def curve_in_square(self, k, A, B, h, n=8):
        return [
            self.model.lifted(
                k,
                A[0] + (B[0] - A[0]) * s / n,
                A[1] + (B[1] - A[1]) * s / n,
                self.L,
                h,
            )
            for s in range(n + 1)
        ]

    def curve_between(self, q1, q2, h):
        local = self.local
        k = self.square_of([q1, q2])
        if k is not None:
            return self.curve_in_square(k, local(q1, k), local(q2, k), h)
        if q1 < self.n_data and q2 < self.n_data:
            crossing = self.seam_point(q1, q2)
            if crossing is not None:
                (k1, m1), (k2, m2) = crossing
                first = self.curve_in_square(k1, local(q1, k1), m1, h)
                return first + self.curve_in_square(k2, m2, local(q2, k2), h)
        return [self.pos(q1, h), self.pos(q2, h)]

    def plaquette_triangles(self, qubits):
        triangles, covered = [], set()
        for s, cells in self.around.items():
            if len(cells) == 4 and all(c in qubits for c in cells):
                site = self.n_data + s
                triangles += [(site, c1, c2) for c1, c2 in self.consecutive(cells)]
                covered.update(cells)
                covered.add(site)
        for s, cells in self.around.items():
            site = self.n_data + s
            if site not in qubits:
                continue
            for c1, c2 in self.consecutive(cells):
                triangle = (site, c1, c2)
                if c1 in qubits and c2 in qubits and triangle not in triangles:
                    triangles.append(triangle)
                    covered.update(triangle)
        return triangles, covered

    def add_vertex_wedges(self, region, lift, label, qubits, covered):
        for vertex in self.vertices:
            cells, ring = vertex["cells"], vertex["ring"]
            pairs = self.cyclic_pairs(cells)
            full = all(c in qubits for c in cells)

            def filled(m):
                if full:
                    return True
                c1, c2 = pairs[m]
                if c1 not in qubits or c2 not in qubits:
                    return False
                return ring[m] is None or not set(self.around[ring[m]]) <= qubits

            wedges = [m for m in range(len(cells)) if filled(m)]
            for m in wedges:
                for verts, faces in self.wedge_pieces(vertex, pairs[m], lift):
                    region.add_mesh(verts, faces, label)
                covered.update(pairs[m])
                self.frames += self.curve_between(*pairs[m], self.frame_lift) + [None]
            for m, cell in enumerate(cells):
                if ((m - 1) % len(cells) in wedges) != (m in wedges):
                    k = self.builder.cells[cell][0]
                    spoke = self.curve_in_square(
                        k, vertex["at"][k], self.local(cell, k), self.frame_lift
                    )
                    self.frames += spoke + [None]

    def add_region(self, kind, label, qubits):
        region, lift = self.regions[kind], self.lift[kind]
        triangles, covered = [], set()
        if kind != "logical":
            triangles, covered = self.plaquette_triangles(qubits)
        for triangle in triangles:
            for verts, faces in self.triangle_pieces(triangle, lift):
                region.add_mesh(verts, faces, label)
        if kind != "logical":
            self.add_vertex_wedges(region, lift, label, qubits, covered)

        edge_count = {}
        for triangle in triangles:
            for edge in itertools.combinations(triangle, 2):
                edge = frozenset(edge)
                edge_count[edge] = edge_count.get(edge, 0) + 1
        for q1, q2 in itertools.combinations(sorted(qubits), 2):
            edge = frozenset((q1, q2))
            if edge in self.adjacent and edge not in edge_count:
                region.lines += self.curve_between(q1, q2, lift) + [None]
                covered.update((q1, q2))
        for q in qubits - covered:
            region.add_dot(self.pos(q, lift), label)
        for edge, count in edge_count.items():
            if count == 1:
                self.frames += self.curve_between(*edge, self.frame_lift) + [None]

    def qubits(self):
        b, n_data = self.builder, self.n_data
        data = range(n_data)
        ancillas = range(n_data, n_data + len(b.sites))
        lift = self.frame_lift if self.fmt == "plotly" else 0.005
        points = {
            "data": [self.pos(q, lift) for q in data],
            "ancilla": [self.pos(q, lift) for q in ancillas],
        }
        labels = {
            "data": [
                f"data qubit {q}: module {b.cells[q][0]}, cell {b.cells[q][1:]}"
                for q in data
            ],
            "ancilla": [f"ancilla {q}: site {self.site(q)}" for q in ancillas],
        }
        return points, labels

    def threejs_payload(self, patches, edges):
        labels, label_id = [], {}
        meshes = {}
        for kind, region in self.regions.items():
            face_labels = []
            for first, _, _ in region.faces:
                label = region.vert_labels[first]
                if label not in label_id:
                    label_id[label] = len(labels)
                    labels.append(label)
                face_labels.append(label_id[label])
            meshes[kind] = dict(
                pos=[v for vert in region.verts for v in vert],
                index=[v for face in region.faces for v in face],
                label=face_labels,
            )
        points = [p for _, _, rows in patches for row in rows for p in row]
        center = [sum(p[d] for p in points) / len(points) for d in range(3)]
        qubits, qubit_labels = self.qubits()
        return dict(
            surfaces=[
                dict(
                    rows=len(gy), cols=len(gx), P=[list(p) for row in rows for p in row]
                )
                for gx, gy, rows in patches
            ],
            edges=polylines(edges),
            frames=polylines(self.frames),
            regions=meshes,
            labels=labels,
            lines={kind: polylines(r.lines) for kind, r in self.regions.items()},
            dots={
                kind: dict(pos=[list(p) for p in r.dots], label=r.dot_labels)
                for kind, r in self.regions.items()
            },
            qubits={kind: [list(p) for p in ps] for kind, ps in qubits.items()},
            qlabels=qubit_labels,
            center=center,
            radius=max(math.dist(p, center) for p in points),
        )

    def plotly_traces(self, patches, edges):
        traces = model_surface_traces(patches)
        traces.append(line_trace(edges, "#555555", 2, name="square edges"))
        traces += region_traces(self.regions, line_width=10, dot_size=7)
        if self.frames:
            traces.append(line_trace(self.frames, "#333333", 2, showlegend=False))
        qubits, labels = self.qubits()
        for kind in ("data", "ancilla"):
            traces.append(qubit_trace(kind, qubits[kind], labels[kind], 4))
        return traces


def save_hyperbolic_html(builder, circuit, name, tick, fmt="threejs"):
    view = HyperbolicView(builder, fmt)
    n_data = builder.n_data
    for kind, tag, paulis in detecting_regions(circuit, tick):
        label = f"{tag}: " + " ".join(
            f"{pauli}{'d' if q < n_data else 'a'}{q}" for q, pauli in paulis.items()
        )
        view.add_region(kind, label, set(paulis))

    patches, edges = surface_patches(builder.surface)
    title = f"detector regions on the {builder.surface.name} surface at tick {tick}"
    path = FIGS_DIR / f"{name}.html"
    if fmt == "threejs":
        return write_threejs(path, view.threejs_payload(patches, edges), title)
    traces = view.plotly_traces(patches, edges)
    return write_plotly(path, traces, title, (1.6, 1.2, 0.8))
