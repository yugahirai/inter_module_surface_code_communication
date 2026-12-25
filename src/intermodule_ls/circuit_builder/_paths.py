from pathlib import Path

PROJECT_DIR = Path(__file__).resolve().parents[3]
CIRCUIT_DIR = PROJECT_DIR / "circuit"
CSV_DIR = PROJECT_DIR / "csv"
FIGS_DIR = PROJECT_DIR / "figs"

PROTOCOL = "remote_lattice_surgery"
DEFAULT_NAME = "local_lattice_surgery_SI1000"
MODULAR_SUFFIX = "_modular"


def rounds_label(rule: str) -> str:
    # "d/2" -> "dover2": the name used in folders, file names and --rounds of plot.py
    rule = rule.replace(" ", "").replace("//", "floorover")
    for text, word in (("/", "over"), ("*", "x"), ("+", "plus"), ("-", "minus")):
        rule = rule.replace(text, word)
    return rule.replace("(", "").replace(")", "")


def protocol_labels(
    tels: bool = False, P: int = 2, widen: int = 0, merge_rounds: str = None
) -> list[str]:
    # what tells a set of circuits from the plain merge with d merged rounds
    labels = []
    if tels:
        labels.append(f"tels_P{P}_w{widen}" if widen else f"tels_P{P}")
    if merge_rounds:
        labels.append(f"rounds_{rounds_label(merge_rounds)}")
    return labels


def is_tels(protocol: str) -> bool:
    return "_tels_P" in protocol


def circuit_path(
    noise: str, schedule: str, d: int, labels: list[str] = (), p: float = None
) -> Path:
    # circuit/[<labels>/]<noise family>/<schedule>/circuit_<protocol>_d<d>_t1_<...>.stim
    # noise: the noise of the file, e.g. SI1000 or SI1000_modular_N10
    # p: None is the circuit without noise
    names = [PROTOCOL, *labels] + ([] if schedule == "lrc_z2z" else [schedule])
    folder = CIRCUIT_DIR / "_".join(labels) / noise.split(MODULAR_SUFFIX)[0] / schedule
    suffix = "without_noise" if p is None else f"p{p}_{noise}"
    return folder / f"circuit_{'_'.join(names)}_d{d}_t1_{suffix}.stim"


def results_path(name: str = DEFAULT_NAME, tels: bool = False, per_round: bool = False):
    # the plain merges and TELS never share a file:
    # csv/<name>.csv and csv/<name>_tels.csv
    name = f"{name}_tels" if tels else name
    return CSV_DIR / (f"{name}_per_round.csv" if per_round else f"{name}.csv")
