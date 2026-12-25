import collections

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from intermodule_ls.circuit_builder._paths import FIGS_DIR

from ._hyperbolic_alloc import (
    data_qubit_coords,
    grid_point,
    is_vertex_corner,
    site_type,
)

SITE_COLOR = {"X": "#FF4040", "Z": "#4DA6FF"}
GREY, ORANGE = "#bbbbbb", "#ff7f0e"


def save(fig, name):
    FIGS_DIR.mkdir(exist_ok=True)
    path = FIGS_DIR / f"{name}.png"
    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    return path


def measurement_ticks(circuit):
    ticks, tick = [], 0
    for inst in circuit.flattened():
        if inst.name == "TICK":
            tick += 1
        elif inst.name in ("M", "MX") and tick not in ticks:
            ticks.append(tick)
    return ticks


def tag(ax, text, xy, offset, **style):
    ax.annotate(text, xy, textcoords="offset points", xytext=offset, **style)


def module_box(ax, k, L, gap, surface):
    ox, oy = surface.origin(k, L, gap)
    box = plt.Rectangle((ox, oy), 2 * L, 2 * L, fill=False, ls="--", ec="tab:red", lw=1)
    ax.add_patch(box)
    return ox, oy


def flat_axes(data, scale, largest):
    span = max(max(x, y) for coords in data.values() for x, y in coords) + 1
    size = (min(scale * span + 3, largest), min(scale * span + 2, largest))
    fig, ax = plt.subplots(figsize=size)
    return fig, ax, span


def finish_flat_axes(ax, span, xmax, labelsize, grid_alpha):
    ax.set_xlim(-2, xmax)
    ax.set_ylim(span + 2, -3)
    ax.set_aspect("equal")
    ax.set_xticks(range(0, span + 1, 2))
    ax.set_yticks(range(0, span + 1, 2))
    ax.tick_params(labelsize=labelsize)
    ax.grid(alpha=grid_alpha)


def plot_modules(L, gap, surface, sites):
    data = data_qubit_coords(L, gap, surface)
    n_data = surface.N * L * L
    fig, ax, _ = flat_axes(data, 0.25, 40)
    for k in data:
        ox, oy = module_box(ax, k, L, gap, surface)
        ax.annotate(f"module {k}", (ox, oy - 1), fontsize=7, color="tab:red")

    index = 0
    for coords in data.values():
        label = "data" if index == 0 else None
        ax.scatter(*zip(*coords), s=40, c="k", zorder=2, label=label)
        for xy in coords:
            tag(ax, str(index), xy, (4, -9), fontsize=5)
            index += 1

    ancilla = dict(s=30, c="w", edgecolors="k", marker="s", zorder=3)
    copy = dict(s=14, c=GREY, marker="s", zorder=2)
    for site, cls in enumerate(sites):
        number = str(n_data + site)
        for n, member in enumerate(cls):
            x, y = grid_point(*member, L, gap, surface)
            if n == 0:
                label = "ancilla" if site == 0 else None
                ax.scatter([x], [y], **ancilla, label=label)
                tag(ax, number, (x, y), (4, -9), fontsize=5)
            else:
                label = "same site as ->" if site == 0 and n == 1 else None
                ax.scatter([x], [y], **copy, label=label)
                tag(ax, number, (x, y), (4, -9), fontsize=5, color="#888888")

    ax.legend(loc="upper left", bbox_to_anchor=(1.02, 1), fontsize=8)
    span = 3 * (2 * L + gap) - gap
    finish_flat_axes(ax, span, span + 2, 7, 0.3)
    ax.set_title(f"{surface.name}: {surface.N} modules, L={L}, gap={gap}")
    return save(fig, f"modules_{surface.name}_L{L}_gap{gap}")


def plot_qubit_map(L, gap, surface, sites):
    data = data_qubit_coords(L, gap, surface)
    n_data = surface.N * L * L
    fig, ax, span = flat_axes(data, 0.55, 48)
    for k in data:
        ox, oy = module_box(ax, k, L, gap, surface)
        ax.annotate(f"module {k}", (ox, oy - 0.8), fontsize=10, color="tab:red")

    text = dict(fontsize=6, va="top")
    index = 0
    for coords in data.values():
        label = "data" if index == 0 else None
        ax.scatter(*zip(*coords), s=70, c="k", zorder=3, label=label)
        for x, y in coords:
            tag(ax, f"{index}\n({x},{y})", (x, y), (5, -3), **text)
            index += 1

    n_shared = sum(1 for cls in sites if not is_vertex_corner(cls, L))
    for s, cls in enumerate(sites):
        k, i, j = cls[0]
        x, y = grid_point(k, i, j, L, gap, surface)
        kind = site_type(i, j)
        marker = dict(s=55, c="w", edgecolors=SITE_COLOR[kind], zorder=3)
        if is_vertex_corner(cls, L):
            label = "vertex copy" if s == n_shared else None
            ax.scatter([x], [y], **marker, marker="D", label=label)
        else:
            label = f"ancilla ({kind} site)" if s in (0, 1) else None
            ax.scatter([x], [y], **marker, marker="s", linewidths=1.5, label=label)
        tag(ax, f"{n_data + s}\n({x},{y})", (x, y), (5, -3), **text, color="#444444")
        for member in cls[1:]:
            xy = grid_point(*member, L, gap, surface)
            ax.scatter([xy[0]], [xy[1]], s=22, c=GREY, marker="s", zorder=2)
            tag(ax, f"={n_data + s}", xy, (5, -3), **text, color="#999999")

    finish_flat_axes(ax, span, span + 4, 8, 0.25)
    ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1), fontsize=9)
    ax.set_title(
        f"qubit map, L={L}: index and (x, y); square = ancilla at its own position, "
        "grey = same site in another module",
        fontsize=10,
    )
    return save(fig, f"qubit_map_{surface.name}_L{L}")


def cnot_couplers(circuit):
    couplers = set()
    for inst in circuit.flattened():
        if inst.name == "CX":
            t = [target.value for target in inst.targets_copy()]
            couplers.update(frozenset(pair) for pair in zip(t[::2], t[1::2]))
    return couplers


def connectivity_axes(builder):
    width = max(x for x, _ in builder.coords.values()) + 2
    height = max(y for _, y in builder.coords.values()) + 2
    panel_w = min(0.2 * width + 3, 30)
    panel_h = panel_w * height / width + 1.5
    if width / height > 1.8:
        return plt.subplots(2, 1, figsize=(panel_w, panel_h + min(panel_w, 14)))
    return plt.subplots(1, 2, figsize=(2 * panel_w, panel_h))


def draw_couplers(ax, builder, inside, across):
    L, gap, surface = builder.L, builder.gap, builder.surface
    xy = builder.coords
    for k in range(surface.N):
        ox, oy = module_box(ax, k, L, gap, surface)
        label = dict(ha="center", fontsize=8, color="tab:red")
        ax.annotate(str(k), (ox + L, oy - 0.6), **label)
    for couplers, style in (
        (inside, dict(color=GREY, lw=0.8, zorder=1)),
        (across, dict(color=ORANGE, lw=0.9, alpha=0.8, zorder=2)),
    ):
        for a, b in map(tuple, couplers):
            ax.plot([xy[a][0], xy[b][0]], [xy[a][1], xy[b][1]], **style)
    data = range(builder.n_data)
    ancillas = range(builder.n_data, builder.n_data + len(builder.sites))
    ax.scatter(
        [xy[q][0] for q in data],
        [xy[q][1] for q in data],
        s=18,
        c="k",
        zorder=3,
        label="data qubit",
    )
    ax.scatter(
        [xy[q][0] for q in ancillas],
        [xy[q][1] for q in ancillas],
        s=16,
        c="w",
        edgecolors="k",
        marker="s",
        zorder=3,
        label="ancilla",
    )
    inside_label = f"coupler inside a module ({len(inside)})"
    across_label = f"coupler across a seam ({len(across)})"
    ax.plot([], [], color=GREY, lw=1.5, label=inside_label)
    ax.plot([], [], color=ORANGE, lw=1.5, label=across_label)
    ax.set_aspect("equal")
    ax.invert_yaxis()
    ax.set_axis_off()
    ax.legend(
        loc="upper left", bbox_to_anchor=(0, -0.01), ncol=2, fontsize=9, frameon=False
    )


def draw_module_graph(ax, builder, seams):
    L, gap, surface = builder.L, builder.gap, builder.surface
    modules = range(surface.N)
    counts = sorted(set(seams.values()))
    centre = {k: tuple(o + L for o in surface.origin(k, L, gap)) for k in modules}
    box = dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.8)
    for pair, n in seams.items():
        (x1, y1), (x2, y2) = (centre[k] for k in pair)
        width = 1 + 3 * n / max(counts)
        ax.plot([x1, x2], [y1, y2], color=ORANGE, lw=width, alpha=0.75, zorder=1)
        ax.annotate(
            str(n),
            ((x1 + x2) / 2, (y1 + y2) / 2),
            fontsize=7,
            ha="center",
            va="center",
            bbox=box,
            zorder=3,
        )
    ax.invert_yaxis()
    ax.scatter(
        [x for x, _ in centre.values()],
        [y for _, y in centre.values()],
        s=240,
        c="white",
        edgecolors="tab:red",
        zorder=2,
    )
    for k, xy in centre.items():
        ax.annotate(str(k), xy, ha="center", va="center", fontsize=7, zorder=4)
    ax.set_aspect("equal")
    ax.set_axis_off()


def plot_connectivity(builder, circuit, name):
    surface, module_of = builder.surface, builder.module_of
    couplers = cnot_couplers(circuit)
    inside = [c for c in couplers if len({module_of[q] for q in c}) == 1]
    across = [c for c in couplers if len({module_of[q] for q in c}) == 2]
    seams = collections.Counter(frozenset(module_of[q] for q in c) for c in across)
    neighbours = collections.Counter(k for pair in seams for k in pair)

    fig, (ax, graph_ax) = connectivity_axes(builder)
    draw_couplers(ax, builder, inside, across)
    ax.set_title(
        f"{surface.name}, L={builder.L}, ancilla placement '{builder.placement}': "
        f"{len(couplers)} CNOT couplers on {circuit.num_qubits} qubits",
        fontsize=11,
    )
    draw_module_graph(graph_ax, builder, seams)
    graph_ax.set_title(
        f"module graph: {surface.N} modules, {len(seams)} seams, "
        f"{min(neighbours.values())}-{max(neighbours.values())} neighbours "
        f"per module, {min(seams.values())}-{max(seams.values())} "
        "couplers per seam",
        fontsize=11,
    )
    return save(fig, name)
