"""The circuits of both code families, chosen with the same command-line options.

Without --surface: lattice surgery between two surface code patches (intermodule_ls).
With --surface: a modular hyperbolic surface code (modular_hyperbolic).
"""

import argparse
import itertools
import math
import re
from dataclasses import dataclass
from fractions import Fraction
from pathlib import Path
from typing import Callable

import stim

from _module_noise import get_modules
from _noise import MODULAR_SUFFIX
from intermodule_ls.circuit_builder._circuit_builder import (
    MERGE_STAGES,
    TELS_STAGES,
    build_circuit,
    build_tels_circuit,
)
from intermodule_ls.circuit_builder._paths import (
    CIRCUIT_DIR,
    circuit_path,
    protocol_labels,
)
from modular_hyperbolic._circuit_builder import make_builder, schedules
from modular_hyperbolic._hyperbolic_builder import DEFAULT_SCHEDULE
from modular_hyperbolic._surfaces import SURFACE_NAMES

# lattice surgery schedules whose Bell pairs and Bell measurements have a layer of
# their own: the other qubits do not idle during it
FREE_LINK_LAYER_SCHEDULES = (
    "bell_pair_meas",
    "bell_pair_z2z_inward_flip",
    "bell_pair_z2z_outward_flip",
)
# what is built when an option is not given: (lattice surgery, hyperbolic code)
DEFAULTS = {
    "schedule": (["lrc_z2z"], [DEFAULT_SCHEDULE]),
    "d": ([[11, 13]], [[3, 5]]),
    "rounds": (["d"], ["2L+1"]),
}


@dataclass
class Built:
    circuit: stim.Circuit
    modules: dict[int, int]  # qubit -> the module it is in
    free_links: bool  # see _noise.add_noise
    label: str  # for the names of figures
    path: Callable  # (noise model, p, N) -> the file of the circuit
    builder: object = None  # of a hyperbolic code


def number_list(number):
    # "50", "50,100" and "[50,100]" are all accepted
    return lambda text: [number(v) for v in text.strip("[]").split(",") if v.strip()]


def round_count(rule: str, size: int) -> int:
    # rule: a number or a formula in d (or L), e.g. "d/2" or "2L+1"; rounded up
    formula = re.sub(r"(?<=\d)(?=[dL])", "*", rule.replace(" ", ""))
    if not re.fullmatch(r"[dL0-9+\-*/()]+", formula):
        raise SystemExit(f"--rounds: cannot read {rule!r}; e.g. d/2, 2L+1 or 5")
    size = Fraction(size)
    return math.ceil(eval(formula, {"__builtins__": {}}, {"d": size, "L": size}))


def add_circuit_options(parser: argparse.ArgumentParser) -> None:
    parser.add_argument(
        "--surface",
        choices=SURFACE_NAMES,
        help="build the modular hyperbolic surface code on this surface "
        "(default: lattice surgery between two patches)",
    )
    parser.add_argument(
        "--schedule",
        "--schedules",
        nargs="+",
        metavar="SCHEDULE",
        help=f"one or more of {', '.join(MERGE_STAGES)} (default: lrc_z2z). "
        "With --surface: Z2Z_X2X (default), zigzag, and on genus3 also walking, "
        "zigzag_walking, normal_walking, Z2Z_X2X_bell, zigzag_bell",
    )
    parser.add_argument(
        "--d",
        "--L",
        nargs="+",
        type=number_list(int),
        help="code distances d, e.g. --d 3 5 7 (default: 11 13). With --surface: "
        "data qubits L along a side of a module, odd (default: 3 5)",
    )
    parser.add_argument(
        "--rounds",
        "--merge_rounds",
        "--merge-rounds",
        nargs="+",
        metavar="RULE",
        help="number of rounds: a number or a formula in d (or L), e.g. d/2 (rounded "
        "up; d//2 rounds down). Default: d merged rounds; with --surface: 2L+1",
    )
    parser.add_argument(
        "--tels",
        action="store_true",
        help=f"temporally encoded lattice surgery ({', '.join(TELS_STAGES)})",
    )
    parser.add_argument(
        "--P", type=int, default=2, help="with --tels: number of logical Bell pairs"
    )
    parser.add_argument(
        "--widen",
        type=int,
        default=0,
        metavar="K",
        help="with --tels: K more data columns on the left and on the right, so the "
        "vertical lattice surgery paths are d + K columns wide",
    )


def read_circuit_options(parser: argparse.ArgumentParser) -> argparse.Namespace:
    # the options, with the defaults filled in and the sizes checked
    args = parser.parse_args()
    for name, defaults in DEFAULTS.items():
        if getattr(args, name) is None:
            setattr(args, name, defaults[args.surface is not None])
    args.d = sum(args.d, [])
    if args.surface:
        allowed = schedules(args.surface)
        if args.tels or args.widen:
            parser.error("--tels and --widen are options of the lattice surgery")
        if any(L % 2 == 0 for L in args.d):
            parser.error("--L must be odd")
    else:
        allowed = list(TELS_STAGES if args.tels else MERGE_STAGES)
        if args.widen < 0 or (args.widen and not args.tels):
            parser.error("--widen needs --tels and K >= 0")
    if not set(args.schedule) <= set(allowed):
        tels = " with --tels" if args.tels else ""
        parser.error(f"--schedule{tels} must be from {', '.join(allowed)}")
    for size, rule in itertools.product(args.d, args.rounds):
        if round_count(rule, size) < 1:
            parser.error(f"--rounds {rule}: {round_count(rule, size)} rounds")
    # one circuit for each (schedule, d or L, rule of the rounds)
    args.tasks = list(itertools.product(args.schedule, args.d, args.rounds))
    return args


def build(args: argparse.Namespace, schedule: str, size: int, rule: str) -> Built:
    if args.surface:
        return build_hyperbolic_code(args.surface, schedule, size, rule)
    return build_lattice_surgery(args, schedule, size, rule)


def build_lattice_surgery(args, schedule: str, d: int, rule: str) -> Built:
    rule = None if rule == "d" else rule
    rounds = None if rule is None else round_count(rule, d)
    if args.tels:
        circuit = build_tels_circuit(
            d, args.P, schedule=schedule, widen=args.widen, merge_rounds=rounds
        )
    else:
        circuit = build_circuit(d, schedule=schedule, merge_rounds=rounds)
    labels = protocol_labels(args.tels, args.P, args.widen, rule)
    label = "_".join(protocol_labels(args.tels, args.P, args.widen) + [schedule])
    if rounds is not None:
        label += f"_rounds{rounds}"

    def path(noise_model: str, p: float = None, N: float = None) -> Path:
        if p is not None and noise_model.endswith(MODULAR_SUFFIX):
            noise_model = f"{noise_model}_N{N:g}"
        return circuit_path(noise_model, schedule, d, labels, p)

    modules = get_modules(circuit, d, schedule, args.tels)
    return Built(
        circuit, modules, schedule in FREE_LINK_LAYER_SCHEDULES, f"{label}_d{d}", path
    )


def build_hyperbolic_code(surface: str, schedule: str, L: int, rule: str) -> Built:
    builder = make_builder(surface, L, round_count(rule, L), schedule)
    label = f"{surface}_L{L}_r{builder.rounds}"
    if schedule != DEFAULT_SCHEDULE:
        label += f"_s{schedule}"

    def path(noise_model: str, p: float = None, N: float = None) -> Path:
        noise = "without_noise" if p is None else f"p{p}_N{N:g}_{noise_model}"
        return CIRCUIT_DIR / noise_model / surface / f"circuit_{label}_{noise}.stim"

    return Built(builder.build(), builder.module_of, True, label, path, builder)
