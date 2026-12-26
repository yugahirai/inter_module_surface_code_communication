"""Compare TELS with the individual generation of the logical Bell pairs, both
with d/2 merged rounds (Fig. 9 of the paper).

One graph for ZZ and one for XX, error rate against the seam noise factor N.
One color per distance; solid lines are TELS, dashed lines are the lattice
surgery that generates one pair.

With --tels-rate any (default) the TELS line is the chance that at least one of
its P pairs flips, and the lattice surgery line is 1 - (1 - P_L)^P: the chance
that at least one of P separate lattice surgeries flips, each with the measured
error rate P_L. With --tels-rate mean both are per pair.

--d-rounds adds the lattice surgery with d merged rounds (dotted lines), treated
in the same way as the one with d/2 rounds.

    python src/plot_compare_dover2.py --schedule bell_pair_meas --d-rounds
    python src/plot_compare_dover2.py
    python src/plot_compare_dover2.py --tels-rate mean --d 5 9 13 --pdf
"""

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import sinter

import plot
from intermodule_ls.circuit_builder._paths import DEFAULT_NAME, FIGS_DIR, results_path

# Legend text: edit here. {P} becomes the number of TELS pairs, $...$ is math and
# \\n starts a new line.
# The first line of each is the lattice surgery of one pair, the second is TELS and
# the third is the lattice surgery with d rounds (--d-rounds).
LEGEND_TITLE = "Protocol"
LEGEND_LABELS = {
    # --tels-rate any: at least one of the P pairs flips
    "any": (
        "Individually generated\nwith $d/2$ rounds",
        "Inter-module TELS",
        "Individually generated\nwith $d$ rounds",
    ),
    # --tels-rate mean: flips per pair, averaged over the P pairs
    "mean": (
        "Remote lattice surgery, $P_L$",
        "TELS ($P={P}$), mean per pair",
        "Remote lattice surgery with $d$ rounds, $P_L$",
    ),
}
PLAIN_STYLE = ("o", "--")
TELS_STYLE = ("s", "-")
FULL_STYLE = ("^", ":")


def load(args, tels: bool, rounds: str = None) -> list[dict]:
    rounds = rounds or args.rounds
    path = results_path(args.name, tels)
    if not path.exists():
        raise SystemExit(f"no results file {path}")
    records = plot.load_and_aggregate(path)
    records = plot.select_rounds(records, rounds)
    records = plot.select_tels(records, args.tels if tels else None)
    schedule = (args.tels_schedule or args.schedule) if tels else args.schedule
    selected = []
    for rec in records:
        match = plot.MODULAR_PATTERN.match(rec["noise_model"])
        if (
            match is not None
            and match["base"] == args.noise_model
            and rec["schedule"] == schedule
            and rec["decoder"] == args.decoder
            and abs(rec["p"] - args.p) < 1e-12
            and (args.d is None or rec["d"] in args.d)
            and rec["obs_errors"]
        ):
            selected.append({**rec, "N": float(match["N"])})
    if not selected:
        kind = "TELS" if tels else "lattice surgery"
        raise SystemExit(
            f"no {kind} data for schedule={schedule}, rounds={rounds}, "
            f"noise model={args.noise_model}, decoder={args.decoder} in {path}"
        )
    return selected


def with_rate(rec: dict, errors: int, shots: int) -> dict:
    fit = sinter.fit_binomial(
        num_shots=shots, num_hits=errors, max_likelihood_factor=1e3
    )
    return {
        **rec,
        "errors": errors,
        "rate": errors / shots,
        "ci_low": fit.low,
        "ci_high": fit.high,
    }


def plain_rates(records: list[dict], kind: int, repeat: int = 1) -> list[dict]:
    # kind: 0 for ZZ, 1 for XX
    # repeat: P_L becomes 1 - (1 - P_L)^repeat, at least one flip in that many runs
    out = []
    for rec in records:
        rec = with_rate(rec, rec["obs_errors"].get(kind, 0), rec["shots"])
        for key in ("rate", "ci_low", "ci_high"):
            rec[key] = 1 - (1 - rec[key]) ** repeat
        out.append(rec)
    return out


def tels_rates(records: list[dict], kind: int, rate: str) -> list[dict]:
    out = []
    for rec in records:
        if rate == "any":
            errors = rec["any_errors"].get(plot.ANY_OBSERVABLES[kind], 0)
            out.append(with_rate(rec, errors, rec["shots"]))
        else:
            # observables are ordered ZZ, XX of pair 1, then of pair 2, ...
            pairs = [i for i in rec["obs_errors"] if i % 2 == kind]
            errors = sum(rec["obs_errors"][i] for i in pairs)
            out.append(with_rate(rec, errors, rec["shots"] * len(pairs)))
    return out


def draw_panel(ax, lines: list[tuple], N_values: list[float], title: str):
    distances, bests, highs = set(), [], []
    for (marker, linestyle), records in lines:
        for d in sorted({rec["d"] for rec in records}):
            recs = sorted(
                (r for r in records if r["d"] == d and r["errors"] > 0),
                key=lambda r: r["N"],
            )
            if not recs:
                continue
            rates = np.array([r["rate"] for r in recs])
            high = np.array([r["ci_high"] for r in recs])
            plot.band_plot(
                ax,
                np.array([r["N"] for r in recs]),
                rates,
                np.array([r["ci_low"] for r in recs]),
                high,
                color=plot.distance_color(d),
                marker=marker,
                linestyle=linestyle,
                label=None,
                band_alpha=0.07,
            )
            distances.add(d)
            bests += list(rates)
            highs += list(high)
    if not bests:
        raise SystemExit(f"no {title} points with measured errors to plot")

    plot.set_log_axes_vs_N(ax, N_values)
    ax.set_xlim(min(N_values) / 1.15, max(N_values) * 1.15)
    ax.yaxis.set_major_formatter(plot.LogFormatterMathtext())
    ax.yaxis.set_minor_formatter(plot.FuncFormatter(lambda v, _: ""))
    ax.set_title(title, fontsize=plot.FONT_SIZE_LABEL)
    ax.tick_params(axis="both", labelsize=plot.FONT_SIZE_TICK)
    ax.grid(True, which="major", alpha=0.35)
    return distances, (min(bests) / 2, max(highs) * 1.5)


def default_output(args, P: str) -> Path:
    rounds = "d" if args.rounds == "d" else plot.rounds_label(args.rounds)
    name = (
        f"compare_remote_vs_tels_P{P}_{args.tels_rate}_rounds_{rounds}_p{args.p:g}_"
        f"{args.noise_model}_{args.schedule}_vs_"
        f"{args.tels_schedule or args.schedule}_{args.decoder}"
    )
    if args.d_rounds:
        name += "_with_d_rounds"
    return FIGS_DIR / name


def parse_args():
    parser = argparse.ArgumentParser(
        description="Compare TELS with the lattice surgery that generates one pair "
        "(ZZ and XX against N)."
    )
    parser.add_argument(
        "--rounds", default="d/2", help="the --merge_rounds of both (default: d/2)"
    )
    parser.add_argument(
        "--d-rounds",
        "--d_rounds",
        action="store_true",
        help="also plot the lattice surgery with d merged rounds",
    )
    parser.add_argument(
        "--tels", default=None, metavar="P", help="TELS data to use, e.g. 4 or 4_w1"
    )
    parser.add_argument(
        "--tels-rate",
        choices=list(LEGEND_LABELS),
        default="any",
        help="TELS line: any = at least one pair flips (default), "
        "mean = flips per pair, averaged over the pairs",
    )
    parser.add_argument(
        "--plain-label", default=None, help="legend text of the lattice surgery"
    )
    parser.add_argument("--tels-label", default=None, help="legend text of TELS")
    parser.add_argument("--legend-title", default=LEGEND_TITLE)
    parser.add_argument(
        "--schedule",
        default="lrc_z2z",
        choices=plot.SCHEDULES,
        help="schedule of the lattice surgery (default: lrc_z2z)",
    )
    parser.add_argument(
        "--tels-schedule",
        default=None,
        choices=plot.SCHEDULES,
        help="schedule of TELS (default: the same as --schedule)",
    )
    parser.add_argument("--noise-model", "--noise_model", default="SI1000_modular")
    parser.add_argument("--decoder", default="pymatching-correlated")
    parser.add_argument("--p", type=float, default=1e-3)
    parser.add_argument(
        "--d", nargs="+", type=int, default=None, help="only these distances"
    )
    parser.add_argument(
        "--ylim", nargs=2, type=float, default=None, metavar=("LOW", "HIGH")
    )
    parser.add_argument("--name", default=DEFAULT_NAME, help="csv/<name>.csv")
    parser.add_argument("--output", type=Path, default=None)
    parser.add_argument("--pdf", action="store_true")
    return parser.parse_args()


def main():
    args = parse_args()
    plain, tels = load(args, False), load(args, True)
    full = load(args, False, "d") if args.d_rounds else []
    P = tels[0]["tels"]
    N_values = sorted({rec["N"] for rec in plain + tels + full})
    pairs = int(P.split("_")[0])
    plain_label, tels_label, full_label = (
        (given or default).replace("{P}", str(pairs)).replace("\\n", "\n")
        for given, default in zip(
            (args.plain_label, args.tels_label, None), LEGEND_LABELS[args.tels_rate]
        )
    )
    # any pair of TELS is compared with at least one flip in P separate runs
    repeat = pairs if args.tels_rate == "any" else 1

    fig, axes = plt.subplots(
        1, 2, figsize=plot.FIG_SIZE_SIDE_BY_SIDE, sharey=True, constrained_layout=True
    )
    distances, limits = set(), []
    for kind, ax in enumerate(axes):
        lines = [
            (PLAIN_STYLE, plain_rates(plain, kind, repeat)),
            (TELS_STYLE, tels_rates(tels, kind, args.tels_rate)),
        ]
        if full:
            lines.insert(1, (FULL_STYLE, plain_rates(full, kind, repeat)))
        drawn, limit = draw_panel(ax, lines, N_values, plot.OBSERVABLE_NAMES[kind])
        distances |= drawn
        limits.append(limit)

    low, high = args.ylim or (min(lo for lo, _ in limits), max(hi for _, hi in limits))
    axes[0].set_ylim(low, high)
    axes[0].set_ylabel(plot.RATE_LABEL, fontsize=plot.FONT_SIZE_LABEL)
    kinds = [(plain_label, *PLAIN_STYLE, None), (tels_label, *TELS_STYLE, None)]
    if full:
        kinds.insert(1, (full_label, *FULL_STYLE, None))
    plot.draw_all_d_legends(axes[-1], sorted(distances), kinds, args.legend_title)
    label = fig.supxlabel(plot.N_LABEL, fontsize=plot.FONT_SIZE_LABEL)
    fig.draw_without_rendering()
    label.set_x((axes[0].get_position().x0 + axes[-1].get_position().x1) / 2)

    stem = plot.output_stem(args.output) if args.output else default_output(args, P)
    path = plot.save_figure(fig, stem.with_name(stem.name + plot.figure_suffix(args)))
    print(f"Saved plot to {path}")


if __name__ == "__main__":
    main()
