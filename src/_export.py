import re

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import stim
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D

from _module_noise import get_bell_qubits, get_modules
from intermodule_ls.circuit_builder._paths import FIGS_DIR

MODULE_COLORS = ["#2a78d6", "#1baf7a"]
SEAM_COLOR = "#eb6834"
LOCAL_COLOR = "#c3c2b7"
INK = "#0b0b0b"
SECONDARY_INK = "#52514e"
ROW_GAP = 40
VIEW_BOX = re.compile(r'<svg viewBox="0 0 ([\d.]+) ([\d.]+)"')


def stack_rows(rows: list[str]) -> str:
    # one stim diagram per row, placed under each other in a single svg
    parts, width, height = [], 0.0, 0.0
    for number, row in enumerate(rows):
        row_width, row_height = map(float, re.search(VIEW_BOX, row).groups())
        body = row[row.index(">", row.index("<svg")) + 1 : row.rindex("</svg>")]
        # ids have to stay unique in the stacked file
        body = body.replace('id="', f'id="row{number}_')
        body = body.replace("url(#", f"url(#row{number}_")
        parts.append(
            f'<svg x="0" y="{height:g}" width="{row_width:g}" height="{row_height:g}" '
            f'viewBox="0 0 {row_width:g} {row_height:g}">{body}</svg>'
        )
        width, height = max(width, row_width), height + row_height + ROW_GAP
    height -= ROW_GAP
    return (
        f'<svg viewBox="0 0 {width:g} {height:g}" version="1.1" '
        f'xmlns="http://www.w3.org/2000/svg">\n' + "\n".join(parts) + "\n</svg>\n"
    )


def write_diagram(
    circuit: stim.Circuit, name: str, filter_coords=(), ticks_per_row: int = None
):
    # figs/<name>.svg: the circuit and its detecting regions, tick by tick
    # ticks_per_row: ticks drawn in one row; None leaves the layout to stim
    circuit = circuit.without_noise()
    pieces = circuit.num_ticks + 1
    starts = range(0, pieces, ticks_per_row) if ticks_per_row else [0]
    rows = [
        str(
            circuit.diagram(
                "detslice-with-ops-svg",
                tick=range(start, min(start + ticks_per_row, pieces))
                if ticks_per_row
                else range(pieces),
                rows=1 if ticks_per_row else None,
                filter_coords=filter_coords,
            )
        )
        for start in starts
    ]
    FIGS_DIR.mkdir(parents=True, exist_ok=True)
    path = FIGS_DIR / f"{name}.svg"
    path.write_text(stack_rows(rows) if ticks_per_row else rows[0], encoding="utf-8")
    return path


def export_diagrams(circuit: stim.Circuit, label: str, ticks_per_row: int = None):
    # one diagram for each observable, and one with every detector
    stem = "circuit_detslice-with-ops"
    for n in range(circuit.num_observables):
        write_diagram(circuit, f"{stem}_{label}_L{n}", [f"L{n}"], ticks_per_row)
    write_diagram(circuit, f"{stem}_full_{label}", [], ticks_per_row)


def get_used_qubits_and_couplers(circuit: stim.Circuit):
    used = set()
    couplers = set()
    for inst in circuit.flattened():
        targets = [
            g.value
            for g in inst.targets_copy()
            if g.is_qubit_target or g.is_x_target or g.is_z_target
        ]
        if inst.name != "QUBIT_COORDS":
            used.update(targets)
        if inst.name == "CX":
            couplers |= {frozenset(pair) for pair in zip(targets[::2], targets[1::2])}
    return used, [tuple(coupler) for coupler in couplers]


def legend_marker(marker: str, color: str, label: str, markersize: int = 10):
    return Line2D(
        [],
        [],
        marker=marker,
        linestyle="none",
        color=color,
        markersize=markersize,
        label=label,
    )


def export_connectivity(
    circuit: stim.Circuit,
    d: int,
    label: str = "lrc_z2z",
    schedule: str = "lrc_z2z",
    tels: bool = False,
):
    modules = get_modules(circuit, d, schedule, tels)
    used, edges = get_used_qubits_and_couplers(circuit)
    coords = {
        qubit: (xy[0], xy[1])
        for qubit, xy in circuit.get_final_qubit_coordinates().items()
        if qubit in used
    }
    seam = [(a, b) for a, b in edges if modules[a] != modules[b]]
    local = [(a, b) for a, b in edges if modules[a] == modules[b]]
    seam_qubits = {qubit for edge in seam for qubit in edge}

    xs = [x for x, y in coords.values()]
    ys = [y for x, y in coords.values()]
    width, height = max(xs) - min(xs) + 2, max(ys) - min(ys) + 2
    scale = 12 / width
    fig, ax = plt.subplots(figsize=(12, height * scale + 1.6))
    size = (300 * scale) ** 2 / 300

    def segments(pairs):
        return [[coords[a], coords[b]] for a, b in pairs]

    ax.add_collection(
        LineCollection(segments(local), colors=LOCAL_COLOR, linewidths=1.2, zorder=1)
    )
    ax.add_collection(
        LineCollection(segments(seam), colors=SEAM_COLOR, linewidths=3.5, zorder=2)
    )

    bell = get_bell_qubits(circuit, d, schedule, tels) & set(coords)
    kinds = (
        ("o", {q for q, (x, y) in coords.items() if x % 2 == 0} - bell),
        ("s", {q for q, (x, y) in coords.items() if x % 2 != 0} - bell),
        ("D", bell),
    )
    for marker, kind in kinds:
        for module, color in enumerate(MODULE_COLORS):
            group = [q for q in coords if q in kind and modules[q] == module]
            ax.scatter(
                [coords[q][0] for q in group],
                [coords[q][1] for q in group],
                s=size,
                marker=marker,
                color=color,
                edgecolors=[SEAM_COLOR if q in seam_qubits else "white" for q in group],
                linewidths=[2.2 if q in seam_qubits else 1.0 for q in group],
                zorder=3,
            )

    ax.set_aspect("equal")
    ax.set_xlim(min(xs) - 1, max(xs) + 1)
    ax.set_ylim(max(ys) + 1, min(ys) - 1)
    ax.axis("off")
    ax.set_title(
        f"Connectivity of the two surface codes ($d={d}$): "
        f"{len(local)} local couplers, {len(seam)} seam couplers",
        fontsize=14,
        color=INK,
    )

    seam_label = f"seam coupler ({'Bell pair' if bell else 'long-range CNOT'})"
    handles = [
        legend_marker("o", MODULE_COLORS[0], "left module"),
        legend_marker("o", MODULE_COLORS[1], "right module"),
        legend_marker("o", SECONDARY_INK, "data qubit"),
        legend_marker("s", SECONDARY_INK, "ancilla qubit"),
        Line2D([], [], color=LOCAL_COLOR, linewidth=1.5, label="local coupler"),
        Line2D([], [], color=SEAM_COLOR, linewidth=3.5, label=seam_label),
    ]
    if bell:
        handles.insert(4, legend_marker("D", SECONDARY_INK, "Bell pair qubit", 9))
    legend = ax.legend(
        handles=handles,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.0),
        ncol=len(handles),
        frameon=False,
        fontsize=11,
    )
    for text in legend.get_texts():
        text.set_color(SECONDARY_INK)

    FIGS_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIGS_DIR / f"connectivity_{label}.png", bbox_inches="tight", dpi=200)
    plt.close(fig)
