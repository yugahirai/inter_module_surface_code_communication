"""Check and draw the noise channels of the noisy circuits in a directory.

python src/noise_checker.py circuit/intermodule_ls/rounds_dover2
python src/noise_checker.py circuit/modular_hyperbolic/SI1000_modular/genus3 --draw 5
"""

import argparse
import math
import re
from pathlib import Path

import stim

from intermodule_ls.circuit_builder._paths import PROJECT_DIR


def near(x: float, y: float) -> set:
    # the whole numbers around (x, y); stim rounds the coordinates it writes
    return {(round(x + a), round(y + b)) for a in (-0.1, 0.1) for b in (-0.1, 0.1)}


def pull(x: float, y: float) -> tuple:
    # stim draws each later gate of a qubit in a tick 14 right and 16 down;
    # the move that brings the gate at (x, y) back towards its qubit
    for steps in range(100):
        if near(x - 14 * steps, y - 16 * steps) & qubits:
            back = steps * (NOISE_SHIFT - 1)
            return 14 * back, 16 * back
    return 0, 0


def resize(gate: re.Match) -> str:
    # shrink or grow the gate around the center of its box and pull it to its qubit
    x, y = float(gate[1]) + 16, float(gate[2]) + 16
    dx, dy = pull(x, y)
    x, y = x * (1 - NOISE_SCALE) + dx, y * (1 - NOISE_SCALE) + dy
    return (
        f'<g transform="translate({x:g} {y:g}) scale({NOISE_SCALE})">\n{gate[0]}</g>\n'
    )


def move_link(link: re.Match) -> str:
    dx, dy = pull(float(link[1]), float(link[2]))
    return f'<g transform="translate({dx:g} {dy:g})">\n{link[0]}</g>\n'


def noise(name: str, rate: float, targets: list) -> list:
    return [(name, round(rate, 12), target) for target in targets]


def noise_check(circuit: stim.Circuit, N: float, p: float) -> list:
    # the ticks whose noise is not SI1000 with DEP2(N p) after the CX gates between
    # far qubits; an empty list means the circuit matches
    qubit_map = circuit.get_final_qubit_coordinates()
    wrong = []

    for tick, text in enumerate(str(circuit.flattened()).split("TICK")):
        found, expected, used, waiting = [], [], set(), False
        for inst in stim.Circuit(text):
            name, qubits = inst.name, [t.value for t in inst.targets_copy()]
            gate = stim.gate_data(name)
            if gate.is_two_qubit_gate:
                targets = list(zip(qubits[::2], qubits[1::2]))
            else:
                targets = qubits
            rate = (inst.gate_args_copy() or [0])[0]
            if gate.is_noisy_gate and rate:
                found += noise(name, rate, targets)
            if name == "H":
                expected += noise("DEPOLARIZE1", p / 10, qubits)
            if name == "R":
                expected += noise("X_ERROR", 2 * p, qubits)
            if name == "M":
                expected += noise("M", 5 * p, qubits) + noise("DEPOLARIZE1", p, qubits)
            if name == "CX":
                for a, b in targets:
                    # neighbors are sqrt(2) apart; further is a non local CX
                    far = math.dist(qubit_map[a], qubit_map[b]) > 1.5
                    expected += noise("DEPOLARIZE2", N * p if far else p, [(a, b)])
            if name in ("H", "R", "M", "CX"):
                used.update(qubits)
                waiting |= name in ("R", "M")
        if used:  # a layer without gates has no noise
            idle = set(range(circuit.num_qubits)) - used
            expected += noise("DEPOLARIZE1", p / 10, idle)
            if waiting:  # the others are reset or measured
                expected += noise("DEPOLARIZE1", 2 * p, idle)
        if sorted(found) != sorted(expected):
            if not wrong:  # what differs in the first such tick
                print(f"tick {tick}: {sorted(set(found) ^ set(expected))[:4]} ...")
            wrong.append(tick)
    return wrong


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "directory", type=Path, help="checks every SI1000_modular circuit below it"
    )
    parser.add_argument(
        "--draw",
        type=int,
        default=3,
        metavar="SIZE",
        help="draw the circuits of this d (or L of a hyperbolic code); default: 3",
    )
    args = parser.parse_args()
    paths = sorted(args.directory.rglob("*SI1000_modular*.stim"))
    if not paths:
        parser.error("no SI1000_modular circuit in the directory")
    # p and N are read from the file name
    P = re.compile(r"_p([\d.eE+-]+?)_")
    SEAM_FACTOR = re.compile(r"_N([\d.]+?)(?=_|$)")
    FIGS_DIR = PROJECT_DIR / "noise_circuit"
    NOISE_SCALE = 0.5  # size of the noise gates; 1 is the size stim draws
    NOISE_SHIFT = (
        0.5  # distance of the noise gates from their qubit; 1 is where stim puts them
    )
    # a noise gate in the svg: the pink box, its name and the probability under it
    NOISE_GATE = re.compile(
        r'<rect x="([\d.]+)" y="([\d.]+)" width="32" height="32" stroke="black" fill="pink"/>\n'
        r"<text [^\n]*</text>\n"
        r'(?:<text [^\n]*stroke="red"[^\n]*</text>\n)?'
    )
    # the line between the two boxes of a two-qubit noise gate
    NOISE_LINK = re.compile(
        r'<path d="M([\d.]+),([\d.]+) [^\n]*stroke-width="5"/>\n(?=<rect [^\n]*fill="pink")'
    )
    QUBIT = re.compile(r'<circle id="qubit_dot[^"]*" cx="([\d.]+)" cy="([\d.]+)"')

    failed = {}  # (circuit, wrong ticks) -> the N of the circuits that do not match
    for path in paths:
        N = float(SEAM_FACTOR.search(path.stem)[1])
        circuit = stim.Circuit.from_file(path)
        wrong = noise_check(circuit, N, float(P.search(path.stem)[1]))
        print(f"{not wrong} {path}")
        if wrong:
            name = SEAM_FACTOR.sub("", path.stem).removeprefix("circuit_")
            failed.setdefault((name, tuple(wrong)), []).append(N)
        if not re.search(rf"_[dL]{args.draw}_", path.name):
            continue
        diagram = circuit.diagram(
            "detslice-with-ops-svg", tick=range(circuit.num_ticks + 1)
        )
        svg = str(diagram)
        qubits = {(round(float(x)), round(float(y))) for x, y in QUBIT.findall(svg)}
        svg = NOISE_GATE.sub(resize, NOISE_LINK.sub(move_link, svg))

        FIGS_DIR.mkdir(exist_ok=True)
        saved = FIGS_DIR / f"noise_{path.stem.removeprefix('circuit_')}.svg"
        saved.write_text(svg, encoding="utf-8")
        print(f"Saved {saved}")

    if failed:
        for (name, wrong), Ns in sorted(failed.items()):
            print(f"  {name}: N = {', '.join(f'{N:g}' for N in sorted(Ns))}")
            print(f"    ticks {', '.join(map(str, wrong))}")
        print("CAUTION: the circuits above do not match the SI1000 modular noise")
