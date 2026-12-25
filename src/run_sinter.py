"""Sample the noisy circuits of circuit/ with sinter; the results go to csv/.

python src/run_sinter.py 8 --schedule lrc_z2z bell_pair_meas
python src/run_sinter.py 8 --surface genus3 --schedule zigzag walking
"""

import argparse
import csv
import re
from pathlib import Path

import sinter
import stim

from _decoders import CUSTOM_DECODERS, DECODER_ALIASES
from intermodule_ls.circuit_builder._paths import (
    CIRCUIT_DIR,
    CSV_DIR,
    DEFAULT_NAME,
    is_tels,
    results_path,
)
from modular_hyperbolic._hyperbolic_builder import DEFAULT_SCHEDULE

# the names of the noisy circuits of the lattice surgery and of the hyperbolic codes
LATTICE_SURGERY_NAME = re.compile(
    r"circuit_(?P<protocol>.+?)_d(?P<d>\d+)_t(?P<t>\d+)"
    r"_p(?P<p>[\d.eE+-]+)_(?P<noise_model>.+)\.stim$"
)
SURFACE_NAME = re.compile(
    r"circuit_(?P<surface>.+?)_L(?P<L>\d+)_r(?P<r>\d+)(?:_s(?P<schedule>\w+?))?"
    r"_p(?P<p>[\d.eE+-]+)_N(?P<N>[\d.]+)_(?P<noise_model>.+)\.stim$"
)
NUMBERS = {"d": int, "t": int, "L": int, "r": int, "p": float, "N": float}
SORT_KEYS = (
    "noise_model",
    "protocol",
    "surface",
    "schedule",
    "L",
    "r",
    "p",
    "t",
    "d",
    "N",
    "decoder",
)
OBS_MASK_PREFIX = "obs_mistake_mask="


def count_rounds(circuit: stim.Circuit) -> int:
    counts: dict[int, int] = {}
    noiseless_start = True
    for inst in circuit.flattened():
        if inst.name not in ("QUBIT_COORDS", "MPP", "OBSERVABLE_INCLUDE", "TICK"):
            noiseless_start = False
        if inst.name == "M" and not noiseless_start:
            for target in inst.targets_copy():
                counts[target.value] = counts.get(target.value, 0) + 1
    return max(counts.values())


def read_name(path: Path) -> dict:
    # what the name of a noisy circuit says, or None for other files
    surface = SURFACE_NAME.search(path.name)
    match = surface or LATTICE_SURGERY_NAME.search(path.name)
    if match is None:
        return None
    metadata = {
        key: NUMBERS.get(key, str)(value)
        for key, value in match.groupdict(DEFAULT_SCHEDULE).items()
    }
    # the lattice surgery circuits are stored in <noise family>/<schedule>/
    schedule = metadata["schedule"] if surface else path.parent.name
    return dict(metadata=metadata, schedule=schedule, path=path)


def find_circuits(
    circuit_dirs: list[Path], schedules: list[str] = None, surfaces: list[str] = None
) -> list[dict]:
    paths = set()
    for circuit_dir in circuit_dirs:
        if not circuit_dir.is_dir():
            raise SystemExit(f"not a directory: {circuit_dir}")
        paths |= {path.resolve() for path in circuit_dir.rglob("*.stim")}
    found = [read_name(path) for path in sorted(paths)]
    found = [f for f in found if f is not None]
    if surfaces:
        found = [f for f in found if f["metadata"].get("surface") in surfaces]
    if schedules:
        names = {f["schedule"] for f in found}
        missing = [schedule for schedule in schedules if schedule not in names]
        if missing:
            raise SystemExit(f"no circuits for {missing}; found {sorted(names)}")
        found = [f for f in found if f["schedule"] in schedules]
    return found


def collect_tasks(found: list[dict]) -> list[sinter.Task]:
    tasks = []
    for f in found:
        circuit = stim.Circuit.from_file(f["path"])
        metadata = f["metadata"]
        if "protocol" in metadata:
            metadata["rounds"] = count_rounds(circuit)
        tasks.append(sinter.Task(circuit=circuit, json_metadata=metadata))
    return tasks


def observable_masks(stat: sinter.TaskStats) -> dict[str, int]:
    # "E_E_": how often exactly the observables 0 and 2 were wrong
    return {
        key.removeprefix(OBS_MASK_PREFIX): n
        for key, n in (stat.custom_counts or {}).items()
        if key.startswith(OBS_MASK_PREFIX)
    }


def observable_error_counts(stat: sinter.TaskStats) -> list[int]:
    counts = []
    for mask, n in observable_masks(stat).items():
        counts += [0] * (len(mask) - len(counts))
        for i, flag in enumerate(mask):
            if flag == "E":
                counts[i] += n
    return counts


def error_rates(errors: int, shots: int, rounds: int, suffix: str = "") -> dict:
    per_shot = sinter.fit_binomial(
        num_shots=shots, num_hits=errors, max_likelihood_factor=1e3
    )
    per_round = sinter.shot_error_rate_to_piece_error_rate(per_shot, pieces=rounds)
    columns = {}
    for name, fit in (
        (f"ler{suffix}", per_shot),
        (f"ler_per_round{suffix}", per_round),
    ):
        columns[name] = fit.best
        columns[f"{name}_low"] = fit.low
        columns[f"{name}_high"] = fit.high
    return columns


def write_per_round_csv(stats: list[sinter.TaskStats], out_path: Path) -> None:
    rows = []
    for stat in stats:
        metadata = stat.json_metadata
        shots = stat.shots - stat.discards
        rounds = metadata["r"] if "surface" in metadata else metadata["rounds"]
        row = {
            **metadata,
            "decoder": stat.decoder,
            "shots": stat.shots,
            "errors": stat.errors,
            "discards": stat.discards,
            "seconds": stat.seconds,
            **error_rates(stat.errors, shots, rounds),
        }
        counts = observable_error_counts(stat)
        if counts:
            pooled = error_rates(sum(counts), len(counts) * shots, rounds, "_obs_mean")
            row.update(pooled)
        for i, errors in enumerate(counts):
            row[f"errors_obs{i}"] = errors
            row.update(error_rates(errors, shots, rounds, f"_obs{i}"))
        rows.append(row)
    rows.sort(key=lambda row: [row[key] for key in SORT_KEYS if key in row])
    with open(out_path, "w", newline="") as f:
        fieldnames = list(dict.fromkeys(key for row in rows for key in row))
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def results_name(metadata: dict, name: str = None) -> str:
    # the lattice surgery, TELS and the hyperbolic codes never share a file
    if "surface" in metadata:
        return name or metadata["noise_model"]
    return results_path(name or DEFAULT_NAME, is_tels(metadata["protocol"])).stem


def parse_args():
    parser = argparse.ArgumentParser(description="Run sinter on the noisy circuits.")
    parser.add_argument("num_worker", type=int)
    parser.add_argument(
        "more_circuit_dirs", nargs="*", type=Path, metavar="CIRCUIT_DIR"
    )
    parser.add_argument(
        "--circuit_dir",
        "--circuit-dir",
        nargs="+",
        type=Path,
        default=[],
        help="one or more directories, searched recursively (default: circuit/)",
    )
    parser.add_argument(
        "--schedule",
        "--schedules",
        nargs="+",
        default=None,
        help="only run these schedules, e.g. --schedule lrc_z2z lrc_nz",
    )
    parser.add_argument(
        "--surface",
        nargs="+",
        default=None,
        help="only run the hyperbolic codes on these surfaces, e.g. --surface genus3",
    )
    parser.add_argument(
        "--decoder",
        "--decoders",
        default=None,
        help="a,b runs two decoders (default: pymatching-correlated; for the "
        "hyperbolic codes pymatching_correlated, the same decoder)",
    )
    parser.add_argument(
        "--name",
        default=None,
        help=f"results go to csv/<name>.csv (default: {DEFAULT_NAME}), those of TELS "
        "to csv/<name>_tels.csv, and those of the hyperbolic codes to "
        "csv/<name>.csv (default: csv/<noise model>.csv)",
    )
    parser.add_argument(
        "--max_shots",
        "--max-shots",
        type=lambda v: int(float(v)),
        default=100_000_000_000,
    )
    parser.add_argument(
        "--max_errors", "--max-errors", type=lambda v: int(float(v)), default=1000
    )
    return parser.parse_args()


def main():
    args = parse_args()
    circuit_dirs = [*args.circuit_dir, *args.more_circuit_dirs] or [CIRCUIT_DIR]
    tasks = collect_tasks(find_circuits(circuit_dirs, args.schedule, args.surface))
    shown = ", ".join(str(d) for d in circuit_dirs)
    if not tasks:
        raise SystemExit(f"no noisy circuits found under {shown}")
    print(f"{len(tasks)} circuits from {shown}")

    CSV_DIR.mkdir(exist_ok=True)
    groups = {}  # results file -> its tasks; they are run one after the other
    for task in tasks:
        name = results_name(task.json_metadata, args.name)
        groups.setdefault(name, []).append(task)
    for name, group in groups.items():
        hyperbolic = "surface" in group[0].json_metadata
        default = "pymatching_correlated" if hyperbolic else "pymatching-correlated"
        decoders = (args.decoder or default).strip("[]").split(",")
        resume_path = CSV_DIR / f"{name}.csv"
        per_round_path = CSV_DIR / f"{name}_per_round.csv"
        print(f"{len(group)} circuits -> {resume_path}")
        stats = sinter.collect(
            tasks=group,
            num_workers=args.num_worker,
            decoders=[DECODER_ALIASES.get(decoder, decoder) for decoder in decoders],
            custom_decoders=CUSTOM_DECODERS,
            max_shots=args.max_shots,
            max_errors=args.max_errors,
            save_resume_filepath=str(resume_path),
            print_progress=True,
            count_observable_error_combos=True,
        )
        write_per_round_csv(stats, per_round_path)
        print(f"raw stats:       {resume_path}")
        print(f"per-round stats: {per_round_path}")


if __name__ == "__main__":
    main()
