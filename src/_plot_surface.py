"""Figures of the modular hyperbolic surface codes: plot.py --surface NAME.

python src/plot.py --surface genus3
python src/plot.py --surface genus2_star --basis Z --pdf
python src/plot.py --surface genus3 --figure compare --schedule Z2Z_X2X Z2Z_X2X_bell
python src/plot.py --surface genus3 --figure observables --schedule zigzag
"""

import argparse
from collections import defaultdict
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import sinter
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter, LogFormatterMathtext, LogLocator
from matplotlib.transforms import ScaledTranslation

from _decoders import DECODER_ALIASES
from intermodule_ls.circuit_builder._paths import CSV_DIR, FIGS_DIR
from modular_hyperbolic._circuit_builder import schedules as schedules_of
from modular_hyperbolic._surfaces import SURFACE_NAMES, get_surface
from run_sinter import error_rates, observable_error_counts, observable_masks

PANELS = ["Z", "X"]
RATE_LABEL = "logical error rate per round"
N_LABEL = "N (seam-noise multiplier)"
FONT_SIZE = 20
MARKERS = ["o", "s", "^", "D", "v", "P", "X", "*"]
# --figure panels and compare
PANEL_SCHEDULES = {"Z2Z_X2X": "straight", "zigzag": "zigzag", "walking": "walking"}
PANEL_SIZE = (5.5, 5)
LEGEND_WIDTH = 2.3
COMPARE_SIZE = (13, 7)
COLORS = [f"C{i}" for i in range(10)]
SUMMARY_COLOR = "black"
SUMMARY_WIDTH = 2.4
STYLE = ("o", "-")  # marker and line of a logical qubit
ANY_MARKER, ANY_LINESTYLE = "x", "--"
LINE = dict(markersize=6, linewidth=1.5)
LEGEND_ROWS = 12
LEGEND_GAP = 0.1
LEGEND_LABELS = {"Z2Z_X2X": "lrc_z2z"}
SCHEDULE_STYLES = {
    "Z2Z_X2X": ("o", "-"),
    "Z2Z_X2X_bell": ("s", "-"),
    "zigzag": ("^", "-"),
    "zigzag_bell": ("D", "-."),
}
LINESTYLES = ["-", "--", ":", "-."]
# --figure observables
OBSERVABLE_LEGEND_ROWS = 16
BAND_ALPHA = 0.15
GROUP_KEYS = ("noise_model", "surface", "schedule", "p", "decoder")
NAMED_KEYS = ("noise_model", "surface", "decoder", "schedule")


def load_rows(csv_path):
    rows = []
    for stat in sinter.read_stats_from_csv_files(csv_path):
        meta = stat.json_metadata
        shots = stat.shots - stat.discards
        if shots <= 0 or stat.errors == 0:
            print(f"skip (no errors yet): {meta}")
            continue
        rounds = int(meta["r"])
        counts = observable_error_counts(stat)
        row = {
            **meta,
            "decoder": stat.decoder,
            "shots": shots,
            "errors": stat.errors,
            **error_rates(stat.errors, shots, rounds),
            "obs": [{"errors": n, **error_rates(n, shots, rounds)} for n in counts],
            "masks": observable_masks(stat),
        }
        if counts:
            pooled = error_rates(sum(counts), len(counts) * shots, rounds)
            row["obs_mean"] = {"errors": sum(counts), **pooled}
        row.setdefault("schedule", "Z2Z_X2X")
        rows.append(row)
    if not rows:
        raise SystemExit(f"no finished tasks in {csv_path}")
    return rows


def comparable(key, value):
    if key == "decoder":
        value = DECODER_ALIASES.get(value, value)
    try:
        return float(value)
    except (TypeError, ValueError):
        return str(value).lower()


def select_rows(rows, filters):
    for key, wanted in filters.items():
        if wanted is None:
            continue
        wanted = wanted if isinstance(wanted, list) else [wanted]
        values = {comparable(key, v) for v in wanted}
        kept = [row for row in rows if comparable(key, row[key]) in values]
        if not kept:
            available = ", ".join(sorted({str(row[key]) for row in rows}))
            raise SystemExit(
                f"nothing to plot for --{key} {wanted}; the data has {key}: {available}"
            )
        rows = kept
    return rows


# ---- panels and compare


def panel_series(row, kind):
    k = len(row["obs"]) // 2
    first = kind * k
    rounds = int(row["r"])
    series = {i: row["obs"][first + i] for i in range(k)}
    pooled = sum(obs["errors"] for obs in series.values())
    series["average"] = dict(
        errors=pooled, **error_rates(pooled, k * row["shots"], rounds)
    )
    together = sum(
        n for mask, n in row["masks"].items() if "E" in mask[first : first + k]
    )
    series["any"] = dict(errors=together, **error_rates(together, row["shots"], rounds))
    return series


def color_of(key):
    if isinstance(key, str):
        return SUMMARY_COLOR
    return COLORS[key % len(COLORS)]


def schedule_style(schedule, number):
    if schedule in SCHEDULE_STYLES:
        return SCHEDULE_STYLES[schedule]
    return MARKERS[number % len(MARKERS)], LINESTYLES[number % len(LINESTYLES)]


def draw_panel(ax, rows, styles, kind, N_values, title=None):
    # styles: schedule -> (marker, linestyle); every schedule is drawn on this axes
    keys, lowest, highest = [], [], []
    for schedule, (marker, linestyle) in styles.items():
        of_schedule = sorted(
            (row for row in rows if row["schedule"] == schedule),
            key=lambda row: row["N"],
        )
        series = [(row["N"], panel_series(row, kind)) for row in of_schedule]
        for key in series[0][1] if series else []:
            points = [(N, s[key]) for N, s in series if s[key]["errors"]]
            if not points:
                continue
            xs = np.array([N for N, _ in points])
            ys, low, high = (
                np.array([rates[name] for _, rates in points])
                for name in ("ler_per_round", "ler_per_round_low", "ler_per_round_high")
            )
            color = color_of(key)
            edge = np.array(matplotlib.colors.to_rgba(color)[:3]) * 0.5
            summary = isinstance(key, str)
            cross = key == "any"
            ax.plot(
                xs,
                ys,
                marker=ANY_MARKER if cross else marker,
                linestyle=ANY_LINESTYLE if cross else linestyle,
                color=color,
                markeredgecolor=edge,
                markeredgewidth=2 if cross else 0.8,
                zorder=4 if summary else 3,
                markersize=LINE["markersize"] + 3 * cross,
                linewidth=SUMMARY_WIDTH if summary else LINE["linewidth"],
            )
            ax.fill_between(xs, low, high, color=color, alpha=0.07, linewidth=0)
            if key not in keys:
                keys.append(key)
            lowest.append(ys.min())
            highest.append(high.max())
    if not keys:
        raise SystemExit(f"no {PANELS[kind]} points with measured errors to plot")

    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xticks(N_values)
    ax.set_xticklabels([f"{N:g}" for N in N_values])
    ax.set_xticks([], minor=True)
    ax.set_xlim(min(N_values) / 1.15, max(N_values) * 1.15)
    ax.yaxis.set_major_locator(LogLocator(base=10, numticks=20))
    ax.yaxis.set_minor_locator(LogLocator(base=10, subs=range(2, 10), numticks=20))
    ax.yaxis.set_major_formatter(LogFormatterMathtext())
    ax.yaxis.set_minor_formatter(FuncFormatter(lambda value, _: ""))
    if title:
        ax.set_title(title, fontsize=FONT_SIZE)
    ax.tick_params(axis="both", labelsize=FONT_SIZE)
    ax.grid(True, which="major", alpha=0.35)
    return keys, (min(lowest) / 2, max(highest) * 1.5)


def qubit_legend(ax, keys):
    numbers = sorted(key for key in keys if isinstance(key, int))
    handles = [
        Line2D([], [], color=color_of(i), linewidth=3, label=f"q{i}") for i in numbers
    ]
    handles += [
        Line2D([], [], color=SUMMARY_COLOR, linewidth=3, label="average"),
        Line2D(
            [],
            [],
            color=SUMMARY_COLOR,
            marker=ANY_MARKER,
            linestyle=ANY_LINESTYLE,
            markersize=LINE["markersize"] + 3,
            markeredgewidth=2,
            linewidth=SUMMARY_WIDTH,
            label="any",
        ),
    ]
    return ax.legend(
        handles=handles,
        title="Logical qubit",
        ncols=-(-len(handles) // LEGEND_ROWS),
        handlelength=3,
        loc="upper left",
        bbox_to_anchor=(1.02, 1.0),
        fontsize=FONT_SIZE,
        title_fontsize=FONT_SIZE,
        borderaxespad=0,
        alignment="left",
    )


def schedule_legend(ax, first, styles, title):
    # a second legend under the first one
    fig = ax.figure
    drop = first.get_window_extent().height / fig.dpi + LEGEND_GAP
    below = ax.transAxes + ScaledTranslation(0, -drop, fig.dpi_scale_trans)
    handles = [
        Line2D(
            [],
            [],
            color="0.25",
            marker=marker,
            linestyle=linestyle,
            label=LEGEND_LABELS.get(schedule, schedule),
            **LINE,
        )
        for schedule, (marker, linestyle) in styles.items()
    ]
    ax.legend(
        handles=handles,
        title=title,
        bbox_transform=below,
        handlelength=3,
        loc="upper left",
        bbox_to_anchor=(1.02, 1.0),
        fontsize=FONT_SIZE,
        title_fontsize=FONT_SIZE,
        borderaxespad=0,
        alignment="left",
    )


def panels_figure(rows, schedules, kinds, ylim):
    # one panel for each schedule, one row of panels for each basis
    N_values = sorted({row["N"] for row in rows})
    fig, axes = plt.subplots(
        len(kinds),
        len(schedules),
        figsize=(
            PANEL_SIZE[0] * len(schedules) + LEGEND_WIDTH,
            PANEL_SIZE[1] * len(kinds),
        ),
        sharex=True,
        sharey=True,
        squeeze=False,
        constrained_layout=True,
    )
    keys, limits = [], []
    for line, kind in zip(axes, kinds):
        for ax, schedule in zip(line, schedules):
            drawn, limit = draw_panel(ax, rows, {schedule: STYLE}, kind, N_values)
            keys += [key for key in drawn if key not in keys]
            limits.append(limit)
            if kind == kinds[0]:
                ax.set_title(
                    PANEL_SCHEDULES.get(schedule, schedule), fontsize=FONT_SIZE
                )
        line[0].set_ylabel(f"{PANELS[kind]} {RATE_LABEL}", fontsize=FONT_SIZE)
    low, high = ylim or (min(lo for lo, _ in limits), max(hi for _, hi in limits))
    axes[0][0].set_ylim(low, high)
    qubit_legend(axes[0][-1], keys)
    label = fig.supxlabel(N_LABEL, fontsize=FONT_SIZE)
    fig.draw_without_rendering()
    label.set_x((axes[-1][0].get_position().x0 + axes[-1][-1].get_position().x1) / 2)
    return fig


def compare_figure(rows, schedules, ylim, legend_title):
    # a Z and an X panel with every schedule; legend_title "": no schedule legend
    N_values = sorted({row["N"] for row in rows})
    styles = {
        schedule: schedule_style(schedule, n) for n, schedule in enumerate(schedules)
    }
    fig, axes = plt.subplots(
        1, 2, figsize=COMPARE_SIZE, sharey=True, constrained_layout=True
    )
    keys, limits = [], []
    for kind, ax in enumerate(axes):
        title = f"{PANELS[kind]} observables"
        drawn, limit = draw_panel(ax, rows, styles, kind, N_values, title)
        keys += [key for key in drawn if key not in keys]
        limits.append(limit)
    low, high = ylim or (min(lo for lo, _ in limits), max(hi for _, hi in limits))
    axes[0].set_ylim(low, high)
    axes[0].set_ylabel(RATE_LABEL.capitalize(), fontsize=FONT_SIZE)
    first = qubit_legend(axes[-1], keys)
    axes[-1].add_artist(first)
    first.set_clip_on(False)
    if legend_title:
        schedule_legend(axes[-1], first, styles, legend_title)
    label = fig.supxlabel(N_LABEL, fontsize=FONT_SIZE)
    fig.draw_without_rendering()
    label.set_x((axes[0].get_position().x0 + axes[-1].get_position().x1) / 2)
    return fig


def rows_by_size(rows, schedules):
    groups = {}
    for size in sorted({row["L"] for row in rows}):
        groups[size] = [row for row in rows if row["L"] == size]
        for schedule in schedules:
            counts = sorted(
                {row["r"] for row in groups[size] if row["schedule"] == schedule}
            )
            if len(counts) > 1:
                raise SystemExit(
                    f"{schedule} L={size} has rounds {counts}; choose one with --r"
                )
    return groups


def save_figure(fig, stem, output, pdf, size_suffix):
    # output: another path than figs/<stem>; the size is added to it if there are several
    path = FIGS_DIR / stem if output is None else Path(output)
    suffix = ".pdf" if pdf or path.suffix.lower() == ".pdf" else ".png"
    if path.suffix.lower() in (".png", ".pdf"):
        path = path.with_suffix("")
    if output is not None:
        path = path.with_name(path.name + size_suffix)
    path = path.with_name(path.name + suffix)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=200)
    plt.close(fig)
    print(f"Saved plot to {path}")


# ---- observables


def obs_label(surface, i, count):
    # the first half of the observables are the logical Z, the second half their X
    names = list(get_surface(surface).logical_z)
    k = count // 2
    if i < k:
        return f"{names[i]} (obs{i})"
    return f"X partner of {names[i - k]} (obs{i})"


def fmt(value):
    return f"{value:g}" if isinstance(value, float) else str(value)


def plot_rates(ax, points, color, marker, linestyle, label, band_alpha=BAND_ALPHA):
    if not points:
        return
    xs = np.array([x for x, _ in points], dtype=float)
    ys, low, high = (
        np.array([rates[key] for _, rates in points])
        for key in ("ler_per_round", "ler_per_round_low", "ler_per_round_high")
    )
    edge = np.array(matplotlib.colors.to_rgba(color)[:3]) * 0.5
    ax.plot(
        xs,
        ys,
        marker=marker,
        linestyle=linestyle,
        color=color,
        label=label,
        markersize=6,
        linewidth=1.5,
        markeredgecolor=edge,
        markeredgewidth=0.8,
    )
    ax.fill_between(xs, low, high, color=color, alpha=band_alpha, linewidth=0)


def make_panels(rows, series):
    panels = []
    for value in sorted({row[series] for row in rows}):
        in_series = [row for row in rows if row[series] == value]
        for r in sorted({row["r"] for row in in_series}):
            title = f"{series}={fmt(value)} (r={r})"
            panels.append((title, [row for row in in_series if row["r"] == r]))
    return panels


def minor_tick_label(value, _):
    if f"{value:.1e}"[0] in "25":
        return f"{value:.0e}".replace("e-0", "e-")
    return ""


def style_axes(ax, x_values, xlabel, title):
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xticks(x_values)
    ax.set_xticklabels([f"{v:g}" for v in x_values])
    between = range(int(np.floor(min(x_values))), int(np.ceil(max(x_values))) + 1)
    ax.set_xticks([v for v in between if v not in x_values], minor=True)
    ax.set_xticklabels([], minor=True)
    ax.yaxis.set_major_locator(LogLocator(base=10, numticks=20))
    ax.yaxis.set_minor_locator(LogLocator(base=10, subs=range(2, 10), numticks=20))
    ax.yaxis.set_minor_formatter(FuncFormatter(minor_tick_label))
    ax.tick_params(axis="y", which="minor", labelsize=7)
    ax.set_xlabel(xlabel)
    ax.set_title(title)
    ax.grid(True, which="major", alpha=0.35)
    ax.grid(True, which="minor", alpha=0.12)


def errors_seen(rates):
    return rates["errors"] > 0


def plot_observables(rows, x, series, title, path, observables=None):
    rows = [row for row in rows if row["obs"]]
    if not rows:
        print(f"skip per-observable figure (no observable counts): {title}")
        return
    panels = make_panels(rows, series)
    n_obs = max(len(row["obs"]) for row in rows)
    shown = [i for i in range(n_obs) if observables is None or i in observables]
    x_values = sorted({row[x] for row in rows})
    colors = plt.rcParams["axes.prop_cycle"].by_key()["color"]
    legend_columns = -(-(len(shown) + 2) // OBSERVABLE_LEGEND_ROWS)
    band_alpha = min(BAND_ALPHA, 1.0 / max(len(shown), 1))

    width = 5.5 * len(panels) + 1.8 + 1.5 * (legend_columns - 1)
    fig, axes = plt.subplots(
        1,
        len(panels),
        figsize=(width, 4.8),
        constrained_layout=True,
        sharey=True,
        squeeze=False,
    )
    axes = axes[0]
    for ax, (panel_title, panel_rows) in zip(axes, panels):
        panel_rows = sorted(panel_rows, key=lambda row: row[x])
        surface = panel_rows[0].get("surface")
        for i in shown:
            points = [
                (row[x], row["obs"][i])
                for row in panel_rows
                if i < len(row["obs"]) and errors_seen(row["obs"][i])
            ]
            plot_rates(
                ax,
                points,
                color=colors[i % len(colors)],
                marker=MARKERS[i % len(MARKERS)],
                linestyle="-",
                label=obs_label(surface, i, n_obs),
                band_alpha=band_alpha,
            )
        average = [
            (row[x], row["obs_mean"])
            for row in panel_rows
            if row.get("obs_mean") and errors_seen(row["obs_mean"])
        ]
        plot_rates(ax, average, "k", "o", "-", "average over observables")
        any_observable = [(row[x], row) for row in panel_rows]
        plot_rates(ax, any_observable, "k", "x", "--", "any observable")
        xlabel = f"{x} (seam-noise multiplier)" if x == "N" else x
        style_axes(ax, x_values, xlabel, panel_title)

    axes[0].set_ylabel("Logical error rate per round")
    drawn = [
        row["obs"][i]
        for row in rows
        for i in shown
        if i < len(row["obs"]) and errors_seen(row["obs"][i])
    ]
    drawn += rows
    lowest = min(rates["ler_per_round"] for rates in drawn)
    highest = max(rates["ler_per_round_high"] for rates in drawn)
    axes[0].set_ylim(lowest / 5, highest * 1.5)
    handles, labels = max(
        (ax.get_legend_handles_labels() for ax in axes), key=lambda hl: len(hl[1])
    )
    axes[-1].legend(
        handles,
        labels,
        loc="upper left",
        bbox_to_anchor=(1.02, 1.0),
        fontsize=9,
        borderaxespad=0,
        ncols=legend_columns,
        columnspacing=1.0,
    )
    fig.suptitle(title.replace(", p=", "\np="), fontsize=11)
    fig.savefig(path, dpi=200)
    print(f"saved {path}")
    plt.close(fig)


# ---- command line


def parse_args(argv):
    parser = argparse.ArgumentParser(
        prog="plot.py --surface NAME",
        description="Plot the logical error rates per round of a hyperbolic code "
        "against the seam-noise multiplier N.",
    )
    parser.add_argument("--surface", choices=SURFACE_NAMES, required=True)
    parser.add_argument(
        "--figure",
        choices=["panels", "compare", "observables"],
        default="panels",
        help="panels: one panel per schedule with a line per logical qubit, a Z and "
        "an X row. compare: the schedules on the same axes, a Z and an X panel. "
        "observables: one figure per schedule with every observable",
    )
    parser.add_argument(
        "--csv", type=Path, help="sinter CSV (default: csv/<noise model>.csv)"
    )
    parser.add_argument("--noise-model", "--noise_model", default="SI1000_modular")
    parser.add_argument(
        "--schedule",
        nargs="+",
        help="default: the schedules of the CSV; for panels Z2Z_X2X zigzag walking",
    )
    parser.add_argument("--L", type=int, nargs="+", help="default: one figure per L")
    parser.add_argument("--r", type=int, nargs="+", help="number of rounds")
    parser.add_argument("--p", type=float, default=0.001)
    parser.add_argument("--N", type=float, nargs="+", help="only these N")
    parser.add_argument("--decoder", default="pymatching_correlated")
    parser.add_argument(
        "--basis", nargs="+", choices=PANELS, default=PANELS, help="rows of panels"
    )
    parser.add_argument(
        "--legend-title",
        "--legend_title",
        default="Schedule",
        help="compare: title of the legend of the schedules; '' leaves it out",
    )
    parser.add_argument(
        "--observable",
        type=int,
        nargs="+",
        help="observables: only the lines of these observables",
    )
    parser.add_argument("--x", default="N", help="observables: the x axis")
    parser.add_argument("--series", default="L", help="observables: one panel each")
    parser.add_argument("--ylim", type=float, nargs=2, metavar=("LOW", "HIGH"))
    parser.add_argument(
        "--output",
        type=Path,
        help="path of the figure (default: in figs/); observables: the folder",
    )
    parser.add_argument("--pdf", action="store_true", help="a PDF instead of a PNG")
    return parser.parse_args(argv)


def main(argv):
    args = parse_args(argv)
    surface, noise_model, decoder = args.surface, args.noise_model, args.decoder
    schedules = args.schedule
    if schedules is None and args.figure == "panels":
        schedules = [s for s in PANEL_SCHEDULES if s in schedules_of(surface)]
    csv_path = args.csv or CSV_DIR / f"{noise_model}.csv"
    if not csv_path.exists():
        raise SystemExit(f"no results file {csv_path}")
    rows = load_rows(csv_path)
    filters = dict(
        noise_model=noise_model,
        surface=surface,
        schedule=schedules,
        decoder=decoder,
        L=args.L,
        r=args.r,
        p=args.p,
        N=args.N,
    )
    rows = select_rows(rows, filters)

    if args.figure == "observables":
        group_keys = [key for key in GROUP_KEYS if key not in (args.x, args.series)]
        groups = defaultdict(list)
        for row in rows:
            groups[tuple(row[key] for key in group_keys)].append(row)
        folder = args.output or FIGS_DIR
        folder.mkdir(parents=True, exist_ok=True)
        for values in sorted(groups, key=lambda values: tuple(map(str, values))):
            meta = dict(zip(group_keys, values))
            title = ", ".join(f"{k}={fmt(v)}" for k, v in meta.items())
            stem = "ler_" + "_".join(
                fmt(v) if k in NAMED_KEYS else f"{k}{fmt(v)}" for k, v in meta.items()
            )
            path = folder / f"{stem}_per_observable_vs_{args.x}.png"
            plot_observables(
                groups[values], args.x, args.series, title, path, args.observable
            )
        return

    rows = [row for row in rows if row["obs"]]
    found = sorted({row["schedule"] for row in rows})
    schedules = schedules or found
    missing = [schedule for schedule in schedules if schedule not in found]
    if missing:
        raise SystemExit(f"no data for {missing} in {csv_path}; it has {found}")
    groups = rows_by_size(rows, schedules)
    for size, of_size in groups.items():
        if args.figure == "panels":
            kinds = [PANELS.index(letter) for letter in args.basis]
            fig = panels_figure(of_size, schedules, kinds, args.ylim)
            name = f"panels_{surface}_L{size}_{'_'.join(schedules)}_"
            name += "".join(args.basis)
        else:
            fig = compare_figure(of_size, schedules, args.ylim, args.legend_title)
            name = f"compare_{surface}_L{size}_{'_vs_'.join(schedules)}"
        stem = f"{name}_p{args.p:g}_{noise_model}_{decoder}"
        size_suffix = f"_L{size}" if len(groups) > 1 else ""
        save_figure(fig, stem, args.output, args.pdf, size_suffix)
