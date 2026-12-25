import argparse
import csv
import json
import re
import sys
from collections import defaultdict
from pathlib import Path
from typing import List, Optional, Tuple

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import sinter
from matplotlib.ticker import FuncFormatter, LogFormatterMathtext, LogLocator
from matplotlib.transforms import ScaledTranslation

import _plot_surface
from intermodule_ls.circuit_builder._paths import FIGS_DIR, results_path, rounds_label
from intermodule_ls.circuit_builder._circuit_builder import MERGE_STAGES

# embed TrueType fonts in PDFs; journals often reject the default Type 3 fonts
matplotlib.rcParams["pdf.fonttype"] = 42

FIG_SIZE = (12, 7)
FIG_SIZE_SIDE_BY_SIDE = (12, 7)  # whole figure of --observable 0 1
FONT_SIZE_TICK = 16
FONT_SIZE_LEGEND = 16
LEGEND_GAP = 0.1  # inches
FONT_SIZE_LABEL = 16
OBSERVABLE_NAMES = ["ZZ", "XX"]
ANY_OBSERVABLES = [f"any{name}" for name in OBSERVABLE_NAMES]  # any pair (TELS)
WITH_ANY = "+any"  # ZZ+any: every pair and the any-pair line on one axes
OBS_MASK_PREFIX = "obs_mistake_mask="
XX_OBSERVABLES = [i for i, name in enumerate(OBSERVABLE_NAMES) if name.startswith("XX")]
RATE_LABEL = "Logical error rate"
N_LABEL = "N (seam-noise multiplier)"
PER_ROUND_LABEL = "XX logical error rate per round"
SCHEDULES = list(MERGE_STAGES)  # lrc_z2z, whose protocol has no suffix, is first
OLD_SCHEDULE_NAMES = {
    "z2x": "lrc_z2x",
    "nz": "lrc_nz",
    "z2z_bell": "bell_pair_z2z",
    "z2z_pm": "bell_pair_meas",
    "bm": "haug",
    "bm_bell": "haug_bell",
}
PROTOCOL_SUFFIXES = {
    **{schedule: schedule for schedule in SCHEDULES[1:]},
    **OLD_SCHEDULE_NAMES,
}
TOTAL_STYLE = ("k", "x")
MARKERS = ["o", "s", "^", "D", "v", "P", "X", "*"]
OBSERVABLE_STYLES = [(f"C{i}", marker) for i, marker in enumerate(MARKERS)]
TELS_PATTERN = re.compile(r"_tels_P(\d+(?:_w\d+)?)")
ROUNDS_PATTERN = re.compile(r"_rounds_([a-z0-9]+)")
MODULAR_PATTERN = re.compile(r"^(?P<base>.+)_N(?P<N>[\d.]+)$")
DISTANCE_COLORS = [f"C{i}" for i in range(10)]
OBSERVABLE_LINESTYLES = ["-", "--", ":"]
ANY_LINESTYLE = "-."
ANY_PAIR_MARKER = (5, 1, 0)  # a star, but not the "*" of MARKERS
SCHEDULE_LINESTYLES = ["-", "--", ":", "-."]


def distance_color(d: int) -> str:
    return DISTANCE_COLORS[(max(d - 3, 0) // 2) % len(DISTANCE_COLORS)]


def observable_title(observable: str) -> str:
    if observable == "any":
        return "Any"
    return pair_type(observable) or observable_name(observable_key(observable))


def pair_type(observable: str) -> Optional[str]:
    name = observable.removesuffix(WITH_ANY)
    return name if name in OBSERVABLE_NAMES else None


def merge_any_observables(observables: List[str]) -> List[str]:
    # ZZ XX anyZZ anyXX -> ZZ+any XX+any
    merged = [
        f"{o}{WITH_ANY}" if o in OBSERVABLE_NAMES and f"any{o}" in observables else o
        for o in observables
    ]
    return [
        o
        for o in merged
        if f"{o.removeprefix('any')}{WITH_ANY}" not in merged
        or o not in ANY_OBSERVABLES
    ]


def observable_key(observable: str):
    return observable if observable in ANY_OBSERVABLES else int(observable)


def pair_indices(name: str, indices: List[int]) -> List[int]:
    # observables are ordered ZZ, XX of pair 1, then ZZ, XX of pair 2, ... (TELS)
    size = len(OBSERVABLE_NAMES)
    return [i for i in indices if i % size == OBSERVABLE_NAMES.index(name)]


def observable_name(i) -> str:
    if i in ANY_OBSERVABLES:
        return f"Any {OBSERVABLE_NAMES[ANY_OBSERVABLES.index(i)]}"
    return OBSERVABLE_NAMES[i] if i < len(OBSERVABLE_NAMES) else f"obs {i}"


def protocol_schedule(protocol: str) -> str:
    for suffix, schedule in PROTOCOL_SUFFIXES.items():
        if protocol.endswith(f"_{suffix}"):
            return schedule
    return SCHEDULES[0]


def protocol_tels(protocol: str) -> Optional[str]:
    # "4" for P = 4, "4_w1" with --widen 1
    match = TELS_PATTERN.search(protocol)
    return match[1] if match else None


def protocol_rounds(protocol: str) -> Optional[str]:
    # "dover2" for the circuits made with --merge_rounds d/2
    match = ROUNDS_PATTERN.search(protocol)
    return match[1] if match else None


def select_rounds(records: List[dict], rule: Optional[str]) -> List[dict]:
    # circuits with different numbers of merged rounds are never mixed
    found = sorted(
        {r["merge_rounds"] for r in records if r["merge_rounds"] is not None}
    )
    label = rounds_label(rule) if rule and rule != "d" else None
    if label is None and found:
        print(
            f"  note: leaving out the data with --merge_rounds {found} (see --rounds)"
        )
    if label is not None and label not in found:
        raise RuntimeError(f"No data with --rounds {rule}; found {found or 'only d'}")
    selected = [r for r in records if r["merge_rounds"] == label]
    if not selected:
        raise RuntimeError(
            f"No data with d merged rounds; pass --rounds with one of {found}"
        )
    return selected


def select_tels(records: List[dict], P: Optional[str]) -> List[dict]:
    # TELS circuits are never mixed with the plain merge of the same schedule
    found = sorted({r["tels"] for r in records if r["tels"] is not None})
    if P is None and any(r["tels"] is None for r in records):
        if found:
            print(
                f"  note: leaving out the TELS data (--tels P plots it, P in {found})"
            )
    elif P is None and len(found) == 1:
        P = found[0]
    elif P not in found:
        raise RuntimeError(f"Pass --tels with one of {found}")
    return [r for r in records if r["tels"] == P]


def tels_label(records: List[dict]) -> str:
    P, rounds = records[0]["tels"], records[0]["merge_rounds"]
    label = "" if P is None else f"_tels_P{P}"
    return label if rounds is None else f"{label}_rounds_{rounds}"


def load_and_aggregate(csv_path: Path) -> List[dict]:
    versions: dict[tuple, dict[str, dict]] = defaultdict(dict)

    with open(csv_path) as f:
        reader = csv.DictReader(f, skipinitialspace=True)
        for row_number, row in enumerate(reader):
            meta = json.loads(row["json_metadata"])
            t = meta.get("t")
            if t is not None:
                t = int(t)
            schedule = protocol_schedule(meta.get("protocol", ""))
            tels = protocol_tels(meta.get("protocol", ""))
            rounds = protocol_rounds(meta.get("protocol", ""))
            key = (
                int(meta["d"]),
                float(meta["p"]),
                meta["noise_model"],
                t,
                schedule,
                row["decoder"],
                tels,
                rounds,
            )
            version = versions[key].setdefault(
                row["strong_id"],
                {
                    "shots": 0,
                    "errors": 0,
                    "obs_errors": {},
                    "any_errors": {},
                    "counted_errors": 0,
                },
            )
            version["last_row"] = row_number
            version["shots"] += int(row["shots"])
            version["errors"] += int(row["errors"])
            for mask, count in json.loads(row.get("custom_counts") or "{}").items():
                if mask.startswith(OBS_MASK_PREFIX):
                    version["counted_errors"] += count
                    flags = mask[len(OBS_MASK_PREFIX) :]
                    for k, name in enumerate(ANY_OBSERVABLES):
                        flipped = "E" in flags[k :: len(ANY_OBSERVABLES)]
                        version["any_errors"][name] = version["any_errors"].get(
                            name, 0
                        ) + (count if flipped else 0)
                    for i, flag in enumerate(flags):
                        version["obs_errors"][i] = version["obs_errors"].get(i, 0) + (
                            count if flag == "E" else 0
                        )

    records = []
    for key, by_id in versions.items():
        d, p, noise_model, t, schedule, decoder, tels, rounds = key
        latest = max(by_id.values(), key=lambda version: version["last_row"])
        label = f"d={d}, p={p:g}, t={t}, schedule={schedule}, decoder={decoder}"
        if tels is not None:
            label += f", TELS P={tels}"
        if rounds is not None:
            label += f", rounds={rounds}"
        if len(by_id) > 1:
            ignored = sum(v["shots"] for v in by_id.values() if v is not latest)
            print(
                f"  note: {label} has {len(by_id)} circuit versions in the CSV; "
                f"using the latest, ignoring {ignored} shots of older ones"
            )
        if latest["obs_errors"] and latest["counted_errors"] != latest["errors"]:
            print(
                f"  note: {label} has per-observable counts for only "
                f"{latest['counted_errors']} of {latest['errors']} errors; "
                "its per-observable rates are not plotted"
            )
            latest["obs_errors"] = {}
        shots, errors = latest["shots"], latest["errors"]
        fit = sinter.fit_binomial(
            num_shots=shots, num_hits=errors, max_likelihood_factor=1e3
        )
        records.append(
            {
                "d": d,
                "p": p,
                "t": t,
                "noise_model": noise_model,
                "schedule": schedule,
                "decoder": decoder,
                "tels": tels,
                "merge_rounds": rounds,
                "shots": shots,
                "errors": errors,
                "rate": errors / shots if shots > 0 else 0.0,
                "ci_low": fit.low,
                "ci_high": fit.high,
                "obs_errors": latest["obs_errors"],
                "any_errors": latest["any_errors"],
            }
        )
    return sorted(
        records,
        key=lambda r: (r["p"], r["t"] is None, r["t"] or 0, r["d"]),
    )


def resolve(records: List[dict], key: str, value):
    # the value passed on the command line, or the only one in the CSV
    available = sorted({rec[key] for rec in records}, key=lambda v: (v is None, v))
    if value is None and len(available) != 1:
        flag = key.replace("_", "-")
        raise RuntimeError(
            f"Multiple {key} values in CSV: {available}. Pass --{flag} with one "
            "of them. Use --list to inspect available data."
        )
    if value is not None and value not in available:
        raise RuntimeError(f"{key}={value!r} not found in CSV. Available: {available}")
    return available[0] if value is None else value


def resolve_decoders(records: List[dict], decoder: Optional[str]) -> List[str]:
    available = sorted({rec["decoder"] for rec in records})
    if decoder is None:
        return available
    if decoder not in available:
        raise RuntimeError(
            f"decoder={decoder!r} not found in CSV. Available: {available}"
        )
    return [decoder]


def schedule_label(noise_model: str, schedule: str) -> str:
    return noise_model if schedule == "lrc_z2z" else f"{noise_model}_{schedule}"


def print_available_records(records: List[dict], csv_path: Path) -> None:
    print(f"Available data in {csv_path}:")
    for rec in records:
        t_part = f", t={rec['t']}" if rec["t"] is not None else ""
        print(
            f"  p={rec['p']:g}{t_part}, d={rec['d']}, noise_model={rec['noise_model']}, "
            f"schedule={rec['schedule']}{tels_label([rec])}, "
            f"decoder={rec['decoder']}: "
            f"rate={rec['rate']:.3e} ({rec['shots']} shots, {rec['errors']} errors)"
        )


def default_output_stem(args, p: float, noise_model: str, t: Optional[int]) -> Path:
    kind = "XX_per_round" if args.per_round else "error_rate"
    t_part = f"_t{t}" if t is not None else ""
    return FIGS_DIR / f"{kind}_vs_distance_p{p:g}{t_part}_{noise_model}"


def output_stem(output: Path) -> Path:
    if output.suffix.lower() in {".pdf", ".png"}:
        return output.with_suffix("")
    return output


def figure_suffix(args) -> str:
    wants_pdf = args.output is not None and args.output.suffix.lower() == ".pdf"
    return ".pdf" if args.pdf or wants_pdf else ".png"


def save_figure(fig, figure_path: Path, **kwargs) -> Path:
    figure_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(figure_path, dpi=200, **kwargs)
    plt.close(fig)
    return figure_path


def records_with_errors(records: List[dict]) -> List[dict]:
    return [r for r in records if r["errors"] > 0]


def observable_records(records: List[dict], observable) -> List[dict]:
    out = []
    for rec in records:
        counts = "any_errors" if observable in ANY_OBSERVABLES else "obs_errors"
        errors = rec[counts].get(observable, 0)
        fit = sinter.fit_binomial(
            num_shots=rec["shots"], num_hits=errors, max_likelihood_factor=1e3
        )
        rate, low, high = errors / rec["shots"], fit.low, fit.high
        if "rounds" in rec:
            rate, low, high = (
                sinter.shot_error_rate_to_piece_error_rate(value, pieces=rec["rounds"])
                for value in (rate, low, high)
            )
        out.append(
            {**rec, "errors": errors, "rate": rate, "ci_low": low, "ci_high": high}
        )
    return out


def xx_per_round(records: List[dict]) -> List[dict]:
    out = [
        {
            **rec,
            "rounds": rec["d"],
            "obs_errors": {
                i: count
                for i, count in rec["obs_errors"].items()
                if i in XX_OBSERVABLES
            },
        }
        for rec in records
    ]
    if not any(rec["obs_errors"] for rec in out):
        raise RuntimeError(
            "No per-observable counts in the CSV: --per-round needs them. "
            "Rerun run_sinter.py to collect them."
        )
    return out


def plot_style(args) -> dict:
    style = {"total": True, "rate_label": RATE_LABEL}
    if args.per_round:
        style = {"total": False, "rate_label": PER_ROUND_LABEL}
    style["ylim"] = None if args.ylim is None else (args.ylim[0], args.ylim[1])
    return style


def observable_series(records: List[dict]) -> List[Tuple[str, str, str, List[dict]]]:
    indices = sorted({i for rec in records for i in rec["obs_errors"]})
    series = []
    for i in indices:
        color, marker = OBSERVABLE_STYLES[i % len(OBSERVABLE_STYLES)]
        obs_records = observable_records(records, i)
        series.append((observable_name(i), color, marker, obs_records))
    return series


def format_log_yaxis(
    ax,
    *,
    ymin_floor: Optional[float] = None,
    ymax_ceil: Optional[float] = None,
    ylim: Optional[Tuple[float, float]] = None,
) -> None:
    if ylim is None:
        ymin, ymax = ax.get_ylim()
        if ymin_floor is not None:
            ymin = min(ymin, ymin_floor)
        if ymax_ceil is not None:
            ymax = max(ymax, ymax_ceil)
        ymin = max(ymin, 1e-20)
        ymin = 10.0 ** np.floor(np.log10(ymin))
        ymax = 10.0 ** np.ceil(np.log10(ymax))
    else:
        ymin, ymax = ylim
    ax.set_ylim(ymin, ymax)
    exp_min = int(np.ceil(np.log10(ymin) - 1e-9))
    exp_max = int(np.floor(np.log10(ymax) + 1e-9))
    ax.set_yticks([10.0**exp for exp in range(exp_min, exp_max + 1)])
    ax.yaxis.set_major_formatter(LogFormatterMathtext())


def line_size(marker: str) -> dict:
    # the any line of ZZ+any stands out from the lines of the pairs
    if marker == ANY_PAIR_MARKER:
        return {"markersize": 13, "linewidth": 2.8}
    return {"markersize": 6, "linewidth": 1.5}


def band_plot(ax, xs, ys, lo, hi, *, color, marker, linestyle, label, band_alpha=0.15):
    edge = np.array(matplotlib.colors.to_rgba(color)[:3]) * 0.5
    ax.plot(
        xs,
        ys,
        marker=marker,
        linestyle=linestyle,
        color=color,
        label=label,
        **line_size(marker),
        markeredgecolor=edge,
        markeredgewidth=0.8,
        zorder=3,
    )
    ax.fill_between(xs, lo, hi, color=color, alpha=band_alpha, linewidth=0, zorder=1)


def draw_error_rate_vs_distance(
    ax,
    records: List[dict],
    *,
    p: float,
    t: Optional[int],
    noise_model: str,
    extra_series: Optional[List[Tuple[str, str, str, List[dict]]]] = None,
    title: Optional[str] = None,
    total: bool = True,
    rate_label: str = RATE_LABEL,
    ylim: Optional[Tuple[float, float]] = None,
) -> Optional[float]:
    records = records_with_errors(records)
    if not records:
        raise RuntimeError("No distances with measured errors to plot.")

    total_name = "Any observable" if extra_series else rate_label
    series = [(total_name, *TOTAL_STYLE, records)] if total else []
    for name, color, marker, obs_records in extra_series or []:
        obs_records = records_with_errors(obs_records)
        if obs_records:
            series.append((name, color, marker, obs_records))
    if not series:
        raise RuntimeError("No observable with measured errors to plot.")

    all_d = np.concatenate([[r["d"] for r in recs] for _, _, _, recs in series])
    d_min, d_max = int(all_d.min()), int(all_d.max())
    positive = []
    total_slope: Optional[float] = None

    for index, (name, color, marker, recs) in enumerate(series):
        d_values = np.array([r["d"] for r in recs])
        rates = np.array([r["rate"] for r in recs])
        ci_low = np.array([r["ci_low"] for r in recs])
        ci_high = np.array([r["ci_high"] for r in recs])
        positive += [rates, ci_low, ci_high]

        mask = rates > 0
        fitted = np.count_nonzero(mask) >= 2
        label = name
        if fitted:
            slope, intercept = np.polyfit(d_values[mask], np.log10(rates[mask]), 1)
            label = f"{name} " rf"($\log_{{10}} p = {slope:.3f}\,d {intercept:+.3f}$)"
            if index == 0 and total:
                total_slope = slope
            d_fit = np.linspace(d_values.min(), d_values.max(), 200)
            fit_rates = 10 ** (slope * d_fit + intercept)
            positive.append(fit_rates)
            ax.plot(
                d_fit,
                fit_rates,
                linestyle="--",
                color=color,
                linewidth=1.5,
                alpha=0.7,
                zorder=2,
            )
        band_plot(
            ax,
            d_values,
            rates,
            ci_low,
            ci_high,
            color=color,
            marker=marker,
            linestyle="-" if fitted else "none",
            label=label,
        )

    ax.set_xticks(list(range(d_min, d_max + 1)))
    ax.set_xlim(d_min - 0.5, d_max + 0.5)
    ax.set_yscale("log")
    positive = np.concatenate(positive)
    positive = positive[positive > 0]
    format_log_yaxis(
        ax, ymin_floor=float(positive.min()), ymax_ceil=float(positive.max()), ylim=ylim
    )
    ax.set_xlabel("Code distance $d$", fontsize=FONT_SIZE_LABEL)
    ax.set_ylabel(rate_label, fontsize=FONT_SIZE_LABEL)
    if title is None:
        title = distance_title(p, t, noise_model)
    ax.set_title(title, fontsize=FONT_SIZE_LABEL)
    ax.tick_params(axis="both", labelsize=FONT_SIZE_TICK)
    ax.legend(loc="best", fontsize=FONT_SIZE_LEGEND)
    ax.grid(True, alpha=0.3, which="both")
    return total_slope


def distance_title(p: float, t: Optional[int], noise_model: str) -> str:
    t_part = f"$t={t}$, " if t is not None else ""
    return (
        f"Local lattice surgery logical error rates ($p={p:g}$, {t_part}{noise_model})"
    )


def plot_error_rate_vs_distance(
    records: List[dict],
    figure_path: Path,
    **kwargs,
) -> Tuple[Path, Optional[float]]:
    fig, ax = plt.subplots(figsize=FIG_SIZE)
    total_slope = draw_error_rate_vs_distance(ax, records, **kwargs)
    fig.tight_layout()
    return save_figure(fig, figure_path, bbox_inches="tight"), total_slope


def set_log_axes_vs_N(ax, N_values: List[float]) -> None:
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xticks(N_values)
    ax.set_xticklabels([f"{N:g}" for N in N_values])
    ax.set_xticks([], minor=True)
    ax.yaxis.set_major_locator(LogLocator(base=10, numticks=20))
    ax.yaxis.set_minor_locator(
        LogLocator(base=10, subs=(2, 3, 4, 5, 6, 7, 8, 9), numticks=20)
    )


def draw_error_rate_vs_N(
    axes,
    records: List[dict],
    distances: List[int],
    *,
    row_label: Optional[str] = None,
    total: bool = True,
    rate_label: str = RATE_LABEL,
    ylim: Optional[Tuple[float, float]] = None,
) -> None:
    N_values = sorted({rec["N"] for rec in records})
    observables = sorted({i for rec in records for i in rec["obs_errors"]})
    bests, highs = [], []
    for ax, d in zip(axes, distances):
        panel = sorted((r for r in records if r["d"] == d), key=lambda r: r["N"])
        series = []
        for i in observables:
            color, marker = OBSERVABLE_STYLES[i % len(OBSERVABLE_STYLES)]
            with_counts = [r for r in panel if r["obs_errors"]]
            series.append(
                (
                    f"{observable_name(i)} (obs{i})",
                    color,
                    marker,
                    "-",
                    observable_records(with_counts, i),
                )
            )
        if total:
            series.append(("any observable", *TOTAL_STYLE, "--", panel))
        for label, color, marker, linestyle, recs in series:
            recs = [r for r in recs if r["errors"] > 0]
            if not recs:
                continue
            rates = np.array([r["rate"] for r in recs])
            high = np.array([r["ci_high"] for r in recs])
            bests += list(rates)
            highs += list(high)
            band_plot(
                ax,
                np.array([r["N"] for r in recs]),
                rates,
                np.array([r["ci_low"] for r in recs]),
                high,
                color=color,
                marker=marker,
                linestyle=linestyle,
                label=label,
            )
        set_log_axes_vs_N(ax, N_values)
        ax.yaxis.set_minor_formatter(
            FuncFormatter(
                lambda v, _: (
                    f"{v:.0e}".replace("e-0", "e-") if f"{v:.1e}"[0] in "25" else ""
                )
            )
        )
        ax.tick_params(axis="y", which="minor", labelsize=7)
        ax.set_xlabel("N (seam-noise multiplier)")
        ax.set_title(f"d={d}" if row_label is None else f"{row_label}, d={d}")
        ax.grid(True, which="major", alpha=0.35)
        ax.grid(True, which="minor", alpha=0.12)
    if not bests:
        raise RuntimeError("No points with measured errors to plot.")
    axes[0].set_ylabel(rate_label)
    axes[0].set_ylim(*(ylim or (min(bests) / 5, max(highs) * 1.5)))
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
    )


def panels_figure(rows: int, distances: List[int]):
    return plt.subplots(
        rows,
        len(distances),
        figsize=(5.5 * len(distances) + 1.8, 4.8 * rows),
        constrained_layout=True,
        sharey=True,
        squeeze=False,
    )


def panels_title(p: float, t: Optional[int], base: str) -> str:
    t_part = f", t={t}" if t is not None else ""
    return f"noise_model={base}\np={p:g}{t_part}"


def plot_error_rate_vs_N(
    records: List[dict],
    figure_path: Path,
    *,
    p: float,
    t: Optional[int],
    base: str,
    **style,
) -> Path:
    distances = sorted({rec["d"] for rec in records})
    fig, axes = panels_figure(1, distances)
    draw_error_rate_vs_N(axes[0], records, distances, **style)
    fig.suptitle(panels_title(p, t, base), fontsize=11)
    return save_figure(fig, figure_path)


def all_d_title(p: float, t: Optional[int], base: str) -> str:
    t_part = f", $t={t}$" if t is not None else ""
    return f"{base} ($p={p:g}${t_part})"


def select_all_d_lines(
    records: List[dict],
    observable: str,
    schedules: Optional[List[str]],
    total: bool,
) -> List[Tuple[str, str, str, List[dict]]]:
    with_counts = [r for r in records if r["obs_errors"]]
    indices = sorted({i for rec in records for i in rec["obs_errors"]})
    any_kind = ("any observable", TOTAL_STYLE[1], ANY_LINESTYLE, records)
    if schedules and observable == "all":
        raise RuntimeError(
            "--schedules compares the protocols for one observable: "
            "pass --observable any or the index of one observable"
        )
    if observable == "any" and not schedules and not total:
        raise RuntimeError(
            f"--per-round plots the XX observables: pass --observable all "
            f"or one of {XX_OBSERVABLES}"
        )
    name = pair_type(observable)
    if name is not None:
        if schedules:
            raise RuntimeError(
                "--observable ZZ or XX draws every pair of one protocol: "
                "with --schedules pass --observable anyZZ anyXX or an index"
            )
        found = pair_indices(name, indices)
        if not found:
            raise RuntimeError(f"no {name} observable in the data")
        kinds = [
            (
                f"{i // len(OBSERVABLE_NAMES) + 1}",
                MARKERS[n % len(MARKERS)],
                SCHEDULE_LINESTYLES[n % len(SCHEDULE_LINESTYLES)],
                observable_records(with_counts, i),
            )
            for n, i in enumerate(found)
        ]
        if observable.endswith(WITH_ANY):
            any_records = observable_records(with_counts, f"any{name}")
            kinds.append(("any", ANY_PAIR_MARKER, "-", any_records))
        return kinds
    if observable in ANY_OBSERVABLES:
        if not pair_indices(observable.removeprefix("any"), indices):
            raise RuntimeError(f"no observable for {observable} in the data")
    elif observable not in ("all", "any") and int(observable) not in indices:
        raise RuntimeError(f"observable {observable} not in the CSV (found {indices})")

    if schedules:
        kinds = []
        for n, schedule in enumerate(schedules):
            of_schedule = [r for r in records if r["schedule"] == schedule]
            if observable != "any":
                of_schedule = observable_records(
                    [r for r in of_schedule if r["obs_errors"]],
                    observable_key(observable),
                )
            kinds.append(
                (
                    schedule,
                    MARKERS[n % len(MARKERS)],
                    SCHEDULE_LINESTYLES[n % len(SCHEDULE_LINESTYLES)],
                    of_schedule,
                )
            )
        return kinds
    if observable == "any":
        return [any_kind]
    if observable in ANY_OBSERVABLES:
        return [
            (
                observable_name(observable),
                MARKERS[0],
                OBSERVABLE_LINESTYLES[0],
                observable_records(with_counts, observable),
            )
        ]
    if observable != "all":
        indices = [int(observable)]
    kinds = [
        (
            f"{observable_name(i)} (obs{i})",
            MARKERS[i % len(MARKERS)],
            OBSERVABLE_LINESTYLES[i % len(OBSERVABLE_LINESTYLES)],
            observable_records(with_counts, i),
        )
        for i in indices
    ]
    if observable == "all" and total:
        kinds.append(any_kind)
    return kinds


def draw_all_d_legends(
    ax, distances: List[int], kinds: List[tuple], kinds_title: str
) -> None:
    distance_handles = [
        matplotlib.lines.Line2D(
            [], [], color=distance_color(d), linewidth=3, label=f"$d={d}$"
        )
        for d in distances
    ]
    first = ax.legend(
        handles=distance_handles,
        title="Distance",
        loc="upper left",
        bbox_to_anchor=(1.02, 1.0),
        fontsize=FONT_SIZE_LEGEND,
        title_fontsize=FONT_SIZE_LEGEND,
        borderaxespad=0,
        alignment="left",
    )
    if len(kinds) > 1:
        ax.add_artist(first)
        first.set_clip_on(False)  # otherwise the layout leaves no room for it
        # top edge right below the first legend, whatever size the axes ends up with
        fig = ax.figure
        drop = first.get_window_extent().height / fig.dpi + LEGEND_GAP
        below = ax.transAxes + ScaledTranslation(0, -drop, fig.dpi_scale_trans)
        kind_handles = [
            matplotlib.lines.Line2D(
                [],
                [],
                color="0.25",
                marker=marker,
                linestyle=linestyle,
                **line_size(marker),
                label=label,
            )
            for label, marker, linestyle, _ in kinds
        ]
        ax.legend(
            handles=kind_handles,
            title=kinds_title,
            loc="upper left",
            bbox_to_anchor=(1.02, 1.0),
            bbox_transform=below,
            fontsize=FONT_SIZE_LEGEND,
            title_fontsize=FONT_SIZE_LEGEND,
            borderaxespad=0,
            handlelength=3,
            alignment="left",
        )


def draw_error_rate_vs_N_all_d(
    ax,
    records: List[dict],
    *,
    title: str = "",
    observable: str = "all",
    legend: bool = True,
    total: bool = True,
    rate_label: str = RATE_LABEL,
    ylim: Optional[Tuple[float, float]] = None,
    schedules: Optional[List[str]] = None,
) -> Tuple[List[int], List[tuple]]:
    N_values = sorted({rec["N"] for rec in records})
    kinds = select_all_d_lines(records, observable, schedules, total)

    bests, highs = [], []
    distances = []
    for d in sorted({rec["d"] for rec in records}):
        color = distance_color(d)
        drawn = False
        for _, marker, linestyle, kind_records in kinds:
            recs = sorted(
                (r for r in kind_records if r["d"] == d and r["errors"] > 0),
                key=lambda r: r["N"],
            )
            if not recs:
                continue
            xs = np.array([r["N"] for r in recs])
            rates = np.array([r["rate"] for r in recs])
            high = np.array([r["ci_high"] for r in recs])
            bests += list(rates)
            highs += list(high)
            drawn = True
            band_plot(
                ax,
                xs,
                rates,
                np.array([r["ci_low"] for r in recs]),
                high,
                color=color,
                marker=marker,
                linestyle=linestyle,
                label=None,
                band_alpha=0.15 if len(kinds) == 1 else 0.07,
            )
        if drawn:
            distances.append(d)
    if not bests:
        raise RuntimeError("No points with measured errors to plot.")

    set_log_axes_vs_N(ax, N_values)
    ax.set_xlim(min(N_values) / 1.15, max(N_values) * 1.15)
    ax.yaxis.set_major_formatter(LogFormatterMathtext())
    ax.yaxis.set_minor_formatter(FuncFormatter(lambda v, _: ""))
    ax.set_ylim(*(ylim or (min(bests) / 2, max(highs) * 1.5)))
    ax.set_xlabel(N_LABEL, fontsize=FONT_SIZE_LABEL)
    if schedules and observable == "any":
        rate_label += " (any observable)"
    elif schedules:
        rate_label += f" ({observable_name(observable_key(observable))})"
    elif pair_type(observable):
        rate_label += f" ({pair_type(observable)})"
    elif len(kinds) == 1:
        rate_label += f" ({kinds[0][0]})"
    ax.set_ylabel(rate_label, fontsize=FONT_SIZE_LABEL)
    ax.set_title(title, fontsize=FONT_SIZE_LABEL)
    ax.tick_params(axis="both", labelsize=FONT_SIZE_TICK)
    ax.grid(True, which="major", alpha=0.35)
    if legend:
        draw_all_d_legends(ax, distances, kinds, legend_title(schedules, observable))
    return distances, kinds


def legend_title(schedules: Optional[List[str]], observable: str) -> str:
    if schedules:
        return "Protocol"
    return "Pair" if pair_type(observable) else "Observable"


def plot_error_rate_vs_N_all_d(
    records: List[dict],
    figure_path: Path,
    **kwargs,
) -> Path:
    fig, ax = plt.subplots(figsize=FIG_SIZE, constrained_layout=True)
    draw_error_rate_vs_N_all_d(ax, records, **kwargs)
    return save_figure(fig, figure_path)


def plot_observables_side_by_side(
    records: List[dict],
    figure_path: Path,
    *,
    observables: List[str],
    schedules: Optional[List[str]] = None,
    **style,
) -> Path:
    fig, axes = plt.subplots(
        1,
        len(observables),
        figsize=FIG_SIZE_SIDE_BY_SIDE,
        sharey=True,
        constrained_layout=True,
    )
    distances, limits, kinds = set(), [], []
    for ax, observable in zip(axes, observables):
        drawn, panel_kinds = draw_error_rate_vs_N_all_d(
            ax,
            records,
            title=observable_title(observable),
            observable=observable,
            schedules=schedules,
            legend=False,
            **style,
        )
        distances.update(drawn)
        kinds = max(kinds, panel_kinds, key=len)
        limits.append(ax.get_ylim())
        ax.set_xlabel("")
        ax.set_ylabel("")

    # labels and legends appear once for the whole figure
    axes[0].set_ylim(min(lo for lo, _ in limits), max(hi for _, hi in limits))
    axes[0].set_ylabel(style["rate_label"], fontsize=FONT_SIZE_LABEL)
    draw_all_d_legends(
        axes[-1], sorted(distances), kinds, legend_title(schedules, observables[-1])
    )
    label = fig.supxlabel(N_LABEL, fontsize=FONT_SIZE_LABEL)
    fig.draw_without_rendering()
    label.set_x((axes[0].get_position().x0 + axes[-1].get_position().x1) / 2)
    return save_figure(fig, figure_path)


def select_vs_N(args, records: List[dict], decoder: str) -> dict:
    modular = []
    for rec in records:
        match = MODULAR_PATTERN.match(rec["noise_model"])
        if match:
            modular.append({**rec, "base": match["base"], "N": float(match["N"])})
    bases = sorted({rec["base"] for rec in modular})
    if not bases:
        raise RuntimeError(f"No modular noise models (<name>_N<value>) in {args.csv}")
    base = args.noise_model or (bases[0] if len(bases) == 1 else None)
    if base not in bases:
        raise RuntimeError(f"Pass --noise-model with one of: {bases}")
    modular = [rec for rec in modular if rec["base"] == base]
    if args.schedules:
        name = f"{base}_{'_vs_'.join(args.schedules)}"
    else:
        name = schedule_label(base, args.schedule)
    name += tels_label(modular)
    label = f"{name}_{decoder}"
    p = resolve(modular, "p", args.p)
    t = resolve(modular, "t", args.t)
    subset = [rec for rec in modular if rec["p"] == p and rec["t"] == t]

    print(f"Plotting against N from {args.csv} (p={p:g}, t={t}, noise_model={label})")
    for rec in sorted(subset, key=lambda r: (r["schedule"], r["d"], r["N"])):
        where = f"{rec['schedule']}, " if args.schedules else ""
        print(
            f"  {where}d={rec['d']}, N={rec['N']:g}: rate={rec['rate']:.3e} "
            f"({rec['shots']} shots, {rec['errors']} errors)"
        )
    return {"records": subset, "p": p, "t": t, "name": name, "label": label}


def default_vs_N_stem(args, p: float, t: Optional[int], label: str) -> Path:
    t_part = f"_t{t}" if t is not None else ""
    kind = "" if args.panels else "_all_d"
    if not args.panels and args.observable != ["all"]:
        kind += "".join(
            f"_obs{i}" if i.isdigit() else f"_{i.replace('+', '_')}"
            for i in args.observable
        )
    name = "XX_per_round" if args.per_round else "error_rate"
    return FIGS_DIR / f"{name}_vs_N{kind}_p{p:g}{t_part}_{label}"


def main_vs_N(args, records: List[dict], decoder: str, output: Optional[Path]) -> None:
    selection = select_vs_N(args, records, decoder)
    p, t, label = selection["p"], selection["t"], selection["label"]
    stem = default_vs_N_stem(args, p, t, label) if output is None else output
    records, style = selection["records"], plot_style(args)
    figure_path = Path(f"{stem}{figure_suffix(args)}")
    if args.panels:
        plot_error_rate_vs_N(records, figure_path, p=p, t=t, base=label, **style)
    elif len(args.observable) > 1:
        plot_observables_side_by_side(
            records,
            figure_path,
            observables=args.observable,
            schedules=args.schedules,
            **style,
        )
    else:
        plot_error_rate_vs_N_all_d(
            records,
            figure_path,
            observable=args.observable[0],
            schedules=args.schedules,
            **style,
        )
    print(f"Saved plot to {figure_path}")


def select_vs_d(args, records: List[dict], decoder: str) -> dict:
    p = resolve(records, "p", args.p)
    t = resolve(records, "t", args.t)
    noise_model = resolve(records, "noise_model", args.noise_model)
    subset = [
        rec
        for rec in records
        if rec["p"] == p and rec["t"] == t and rec["noise_model"] == noise_model
    ]
    if not subset:
        raise RuntimeError(
            f"No data matched p={p:g}, t={t}, noise_model={noise_model} in {args.csv}"
        )

    name = schedule_label(noise_model, args.schedule) + tels_label(subset)
    label = f"{name}_{decoder}"
    plot_records = records_with_errors(subset)
    skipped = [r for r in subset if r["errors"] == 0]

    t_part = f", t={t}" if t is not None else ""
    print(
        f"Plotting {len(plot_records)} distance(s) from {args.csv} "
        f"(p={p:g}{t_part}, noise_model={label})"
    )
    for rec in plot_records:
        print(
            f"  d={rec['d']}: rate={rec['rate']:.3e} "
            f"({rec['shots']} shots, {rec['errors']} errors)"
        )
    for rec in skipped:
        print(f"  d={rec['d']}: skipped (0 errors over {rec['shots']} shots)")

    if not plot_records:
        raise RuntimeError(
            f"No distances with measured errors for p={p:g}, t={t}, "
            f"noise_model={label} in {args.csv}"
        )

    extra_series = observable_series(plot_records)
    if not extra_series:
        print(
            "No per-observable counts in the CSV: plotting the total only. "
            "Rerun run_sinter.py to collect them."
        )
    for series_name, _, _, obs_records in extra_series:
        for rec in obs_records:
            print(
                f"  {series_name}, d={rec['d']}: rate={rec['rate']:.3e} "
                f"({rec['errors']} errors)"
            )
    return {
        "records": plot_records,
        "extra_series": extra_series,
        "p": p,
        "t": t,
        "name": name,
        "label": label,
    }


def print_slope(slope: Optional[float], decoder: str) -> None:
    if slope is not None:
        print(f"Slope (log10 rate per d), {decoder}: {slope:.4f}")
    else:
        print(
            f"{decoder}: need at least 2 distances with measured errors for slope fit."
        )


def main_vs_d(args, records: List[dict], decoder: str, output: Optional[Path]) -> None:
    selection = select_vs_d(args, records, decoder)
    p, t, label = selection["p"], selection["t"], selection["label"]
    stem = default_output_stem(args, p, label, t) if output is None else output
    figure_path, slope = plot_error_rate_vs_distance(
        selection["records"],
        Path(f"{stem}{figure_suffix(args)}"),
        extra_series=selection["extra_series"],
        p=p,
        t=t,
        noise_model=label,
        **plot_style(args),
    )
    print(f"Saved plot to {figure_path}")
    if not args.per_round:
        print_slope(slope, decoder)


def main_combined(
    args, records: List[dict], decoders: List[str], output: Optional[Path]
) -> None:
    select = select_vs_N if args.x_axis == "N" else select_vs_d
    selections = [
        select(args, [r for r in records if r["decoder"] == decoder], decoder)
        for decoder in decoders
    ]
    if len({(sel["p"], sel["t"], sel["name"]) for sel in selections}) > 1:
        raise RuntimeError(
            "The decoders do not share p, t and the noise model: "
            "pass --p, --t and --noise-model."
        )
    p, t, name = selections[0]["p"], selections[0]["t"], selections[0]["name"]
    label = f"{name}_{'_vs_'.join(decoders)}"
    count = len(decoders)
    style = plot_style(args)

    limits = []
    if args.x_axis == "d":
        stem = default_output_stem(args, p, label, t)
        fig, axes = plt.subplots(
            1,
            count,
            figsize=(FIG_SIZE[0] * count, FIG_SIZE[1]),
            constrained_layout=True,
            squeeze=False,
        )
        for ax, decoder, sel in zip(axes[0], decoders, selections):
            slope = draw_error_rate_vs_distance(
                ax,
                sel["records"],
                extra_series=sel["extra_series"],
                p=p,
                t=t,
                noise_model=name,
                title=decoder,
                **style,
            )
            limits.append(ax.get_ylim())
            if not args.per_round:
                print_slope(slope, decoder)
        fig.suptitle(distance_title(p, t, name), fontsize=FONT_SIZE_LABEL)
    elif args.panels:
        stem = default_vs_N_stem(args, p, t, label)
        distances = sorted({rec["d"] for sel in selections for rec in sel["records"]})
        fig, axes = panels_figure(count, distances)
        for row, decoder, sel in zip(axes, decoders, selections):
            draw_error_rate_vs_N(
                row, sel["records"], distances, row_label=decoder, **style
            )
            limits.append(row[0].get_ylim())
        fig.suptitle(panels_title(p, t, name), fontsize=11)
    else:
        stem = default_vs_N_stem(args, p, t, label)
        fig, axes = plt.subplots(
            1,
            count,
            figsize=(FIG_SIZE[0] * count, FIG_SIZE[1]),
            constrained_layout=True,
            squeeze=False,
        )
        for index, (ax, decoder, sel) in enumerate(zip(axes[0], decoders, selections)):
            draw_error_rate_vs_N_all_d(
                ax,
                sel["records"],
                title=decoder,
                observable=args.observable[0],
                schedules=args.schedules,
                legend=index == count - 1,
                **style,
            )
            limits.append(ax.get_ylim())
        fig.suptitle(all_d_title(p, t, name), fontsize=FONT_SIZE_LABEL)

    low, high = min(lo for lo, _ in limits), max(hi for _, hi in limits)
    for ax in axes.flat:
        ax.set_ylim(low, high)
        if args.x_axis == "d":
            format_log_yaxis(ax, ylim=style["ylim"])

    stem = stem if output is None else output
    figure_path = save_figure(fig, Path(f"{stem}{figure_suffix(args)}"))
    print(f"Saved plot to {figure_path}")


def make_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Plot local lattice surgery logical error rates from sinter CSV.",
        epilog="With --surface NAME the figures of a modular hyperbolic surface code "
        "are drawn instead; --surface NAME --help lists their options.",
    )
    parser.add_argument(
        "--csv",
        type=Path,
        default=None,
        help=(
            "Path to sinter-format CSV (default: the results of the plain merges, "
            "or with --tels the separate TELS results)"
        ),
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=None,
        help=(
            "Output path stem or file "
            "(default: figs/error_rate_vs_distance_p{p}_t{t}_{noise_model}.png)"
        ),
    )
    parser.add_argument(
        "--p",
        type=float,
        default=None,
        help="Physical error rate to plot (required when CSV has multiple p values)",
    )
    parser.add_argument(
        "--t",
        type=int,
        default=None,
        help="Number of rounds t to plot (required when CSV has multiple t values)",
    )
    parser.add_argument("--noise-model", type=str, default=None)
    parser.add_argument(
        "--schedule",
        nargs="+",
        choices=SCHEDULES,
        default=["lrc_z2z"],
        metavar="SCHEDULE",
        help=(
            "Syndrome extraction schedule of the merged rounds; several names "
            "are the same as --schedules"
        ),
    )
    parser.add_argument(
        "--schedules",
        nargs="+",
        choices=SCHEDULES + ["all"],
        default=None,
        metavar="SCHEDULE",
        help=(
            "With --x-axis N: compare these protocols (or all of them in the CSV) "
            "on one axes for one observable, e.g. --schedules bell_pair_z2z haug "
            "--observable 0 for ZZ; one line per protocol instead of --schedule"
        ),
    )
    parser.add_argument(
        "--rounds",
        metavar="RULE",
        default=None,
        help=(
            "Plot the circuits made with this --merge_rounds, e.g. d/2 "
            "(default: the ones with d merged rounds)"
        ),
    )
    parser.add_argument(
        "--tels",
        metavar="P",
        default=None,
        help=(
            "Plot the TELS circuits with this P, e.g. 4, or 4_w1 for the ones made "
            "with --widen 1 (default: the plain circuits)"
        ),
    )
    parser.add_argument(
        "--decoder",
        type=str,
        default=None,
        help=(
            "Decoder to plot, e.g. pymatching (default: every decoder, "
            "one PNG each, or one PNG for all with --combine)"
        ),
    )
    parser.add_argument(
        "--combine",
        action="store_true",
        help=(
            "One PNG for all the decoders: one graph per decoder, side by side, "
            "with the same y axis"
        ),
    )
    parser.add_argument(
        "--x-axis",
        choices=["d", "N"],
        default="d",
        help=(
            "d: error rate against the distance for one noise model. "
            "N: error rate against the seam noise factor of the modular model, "
            "every distance on one axes, one color per distance"
        ),
    )
    parser.add_argument(
        "--panels",
        action="store_true",
        help="With --x-axis N: one panel per distance, one line per observable",
    )
    parser.add_argument(
        "--observable",
        nargs="+",
        default=["all"],
        help=(
            "With --x-axis N (without --panels): all (default: every observable "
            "and any observable), any, an index (0: ZZ, 1: XX), or ZZ / XX for that "
            "observable of every TELS pair, or anyZZ / anyXX for the chance that it "
            "flips in at least one pair. Several, e.g. --observable 0 1, ZZ XX or "
            "anyZZ anyXX, are drawn side by side with shared labels and legends. "
            "ZZ XX anyZZ anyXX adds the any line to the ZZ and the XX graph"
        ),
    )
    parser.add_argument(
        "--per-round",
        action="store_true",
        help=(
            "Plot only the XX observables (XX before, XX after), as the error rate "
            "per round over d rounds"
        ),
    )
    parser.add_argument(
        "--ylim",
        type=float,
        nargs=2,
        metavar=("LOW", "HIGH"),
        default=None,
        help=(
            "Fixed range of the y axis, e.g. --ylim 1e-8 1, the same for every "
            "plot (default: around the data of each plot)"
        ),
    )
    parser.add_argument(
        "--pdf",
        action="store_true",
        help="Save the plot as a PDF instead of a PNG",
    )
    parser.add_argument(
        "--list",
        action="store_true",
        help="List available p/d/t/noise_model combinations and exit",
    )
    return parser


def main() -> None:
    if any(arg.startswith("--surface") for arg in sys.argv):
        return _plot_surface.main(sys.argv[1:])
    parser = make_parser()
    args = parser.parse_args()
    names = list(dict.fromkeys(args.schedule))
    if len(names) > 1 and args.schedules is None:
        args.schedules = names
    args.schedule = names[0]
    if args.csv is None:
        args.csv = results_path(tels=args.tels is not None)
    if not args.csv.exists():
        parser.error(f"no results file {args.csv}")
    if args.ylim is not None and not 0 < args.ylim[0] < args.ylim[1]:
        parser.error("--ylim needs 0 < LOW < HIGH")
    args.observable = merge_any_observables(args.observable)
    if len(args.observable) > 1:
        if args.x_axis != "N" or args.panels or args.combine:
            parser.error(
                "several --observable need --x-axis N without --panels or --combine"
            )
        if "all" in args.observable:
            parser.error("--observable all cannot be combined with others")
        if len({pair_type(o) is None for o in args.observable}) > 1:
            parser.error(
                "--observable ZZ XX can only be combined with anyZZ anyXX "
                "of the same type"
            )

    records = load_and_aggregate(args.csv)
    if not records:
        raise RuntimeError(f"No data found in {args.csv}")

    if args.list:
        print_available_records(records, args.csv)
        return

    records = select_rounds(records, args.rounds)
    records = select_tels(records, args.tels)
    if args.schedules:
        if args.x_axis != "N" or args.panels:
            parser.error("--schedules needs --x-axis N without --panels")
        present = sorted({r["schedule"] for r in records}, key=SCHEDULES.index)
        if "all" in args.schedules:
            args.schedules = present
        missing = [sched for sched in args.schedules if sched not in present]
        if missing:
            raise RuntimeError(
                f"No data with schedule {missing} in {args.csv} (found {present})"
            )
        records = [r for r in records if r["schedule"] in args.schedules]
    else:
        records = [r for r in records if r["schedule"] == args.schedule]
    if not records:
        raise RuntimeError(f"No data with schedule={args.schedule} in {args.csv}")
    if args.per_round:
        records = xx_per_round(records)
    decoders = resolve_decoders(records, args.decoder)
    output = None if args.output is None else output_stem(args.output)
    if args.combine and len(decoders) > 1:
        main_combined(args, records, decoders, output)
        return
    for decoder in decoders:
        decoder_output = output
        if output is not None and len(decoders) > 1:
            decoder_output = Path(f"{output}_{decoder}")
        decoder_records = [r for r in records if r["decoder"] == decoder]
        if args.x_axis == "N":
            main_vs_N(args, decoder_records, decoder, decoder_output)
        else:
            main_vs_d(args, decoder_records, decoder, decoder_output)


if __name__ == "__main__":
    main()
