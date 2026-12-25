# Inter-module surface-code communication

Circuits and simulation code for the paper

> **Inter-Module Surface-Code Communication at Full Distance with d Noisy Links and d/2 Rounds**<br>

The repository builds [Stim](https://github.com/quantumlib/Stim) circuits for two
kinds of modular surface-code architectures, adds circuit-level noise in which
the gates between modules are `N` times noisier than the gates inside a module,
samples them with [sinter](https://pypi.org/project/sinter/) and
[PyMatching](https://github.com/oscarhiggott/PyMatching), and draws the figures
of the paper.

| Code family | Paper | Selected with |
| --- | --- | --- |
| Lattice surgery between two surface-code patches in different modules, including temporally encoded lattice surgery (TELS) | Sec. III, IV | default |
| Boundary-connected (modular hyperbolic) surface codes on the {4,8} and {4,6} tilings | Sec. V | `--surface genus3` or `--surface genus2_star` |

## Setup

Python 3.12 or later and [uv](https://docs.astral.sh/uv/) are needed.

```sh
uv sync
```

Every command below is run from the repository root.

## Quick start

Each example finishes in under a minute on a laptop.

```sh
# lattice surgery: d = 3, 5 with the proposed d-link interface
uv run src/make_noisy_circuit.py --schedule lrc_z2z --d 3 5 \
    --noise_model SI1000_modular --N 1 10 100
uv run src/run_sinter.py 8 --max_shots 1e6 --max_errors 100
uv run src/plot.py --x-axis N --schedule lrc_z2z --observable 0 1

# {4,8} hyperbolic code: L = 3 with three schedules
uv run src/make_noisy_circuit.py --surface genus3 \
    --schedule Z2Z_X2X zigzag walking --L 3 --N 1 10 100
uv run src/run_sinter.py 8 --surface genus3 --max_shots 1e6 --max_errors 100
uv run src/plot.py --surface genus3
```

The three steps are always the same:

| Step | Script | Writes |
| --- | --- | --- |
| 1. build the circuits and add the noise | `make_noisy_circuit.py` | `circuit/` |
| 2. sample and decode (first argument: number of workers) | `run_sinter.py` | `csv/` |
| 3. plot the logical error rates | `plot.py` | `figs/` |

`run_sinter.py` samples every circuit below `circuit/` until it has
`--max_errors` errors (default 1000) or `--max_shots` shots (default 10^11). It
continues from the CSV file it finds, so a run can be stopped and started again.

## Inter-module lattice surgery

The benchmark is the logical Bell-pair generation of Fig. 6: two patches of
distance `d` in two modules are merged for a number of rounds and split again.
Observable 0 is the logical ZZ and observable 1 the logical XX.

```sh
uv run src/make_noisy_circuit.py --schedule lrc_nz lrc_z2z lrc_z2x --d 3 5 7 \
    --noise_model SI1000_modular --N 1 2 5 10 20 50 100
uv run src/run_sinter.py 8
uv run src/plot.py --x-axis N --schedule lrc_nz lrc_z2z lrc_z2x --observable 0 1
```

`--rounds` sets the number of merged rounds, as a number or as a formula in `d`
(default `d`; `d/2` is rounded up). `plot.py --rounds d/2` selects those results.

| `--schedule` | Interface between the modules |
| --- | --- |
| `lrc_nz` | long-range couplers, standard NZ schedule (2d links) |
| `lrc_z2z` | long-range couplers, hex grid; tiles drift toward the boundaries of the same Pauli type (d links) |
| `lrc_z2x` | long-range couplers, hex grid; tiles drift toward the boundaries of the opposite Pauli type |
| `bell_pair_z2z` | hex grid, d Bell pairs per round (Fig. 3, left) |
| `bell_pair_meas` | hex grid, d/2 Bell pairs and d/2 Bell measurements per round (Fig. 3, right) |
| `bell_pair_z2z_inward_flip`, `bell_pair_z2z_outward_flip` | seams that flip the drift direction of the tiles |
| `haug` | Bell measurements only (Haug et al., arXiv:2510.13541) |
| `nz_bell`, `haug_bell`, `bp` | `lrc_nz` and `haug` with their seam gates carried by Bell pairs |

### Temporally encoded lattice surgery

`--tels` builds the circuit of Fig. 4, which generates `--P` logical Bell pairs
at once (schedules `lrc_z2z` and `bell_pair_meas`). `--widen K` adds K data
columns on the left and on the right, which widens the vertical lattice surgery
paths.

```sh
uv run src/make_noisy_circuit.py --tels --P 4 --rounds d/2 \
    --schedule bell_pair_meas --d 3 5 7 --noise_model SI1000_modular --N 1 10 100
uv run src/run_sinter.py 8
uv run src/plot.py --tels 4 --rounds d/2 --x-axis N --schedule bell_pair_meas \
    --observable ZZ XX anyZZ anyXX
```

`anyZZ` (`anyXX`) is the probability that the ZZ (XX) observable of at least one
of the pairs is flipped.

## Modular hyperbolic surface codes

`--surface` builds a closed surface code made of square modules that are
connected along their boundaries. `--L` is the number of data qubits along a
side of a module (odd), and the default number of rounds is `2L+1`.

| `--surface` | Tiling | Modules | Logical qubits |
| --- | --- | --- | --- |
| `genus3` | {4,8}, tile traversable (Fig. 11) | 8 | 6 |
| `genus2_star` | {4,6}, not tile traversable (Fig. 12) | 6 | 4 |

```sh
uv run src/make_noisy_circuit.py --surface genus3 --schedule Z2Z_X2X zigzag walking \
    --L 3 5 --N 1 2 5 10 20 50 100
uv run src/run_sinter.py 8 --surface genus3
uv run src/plot.py --surface genus3
```

| `--schedule` | Circuit | Surfaces |
| --- | --- | --- |
| `Z2Z_X2X` | straight: every tile drifts in the same direction in every round | both |
| `zigzag` | the drift alternates between two directions | both |
| `walking`, `zigzag_walking`, `normal_walking` | walking circuits, which swap the data and the measure qubits | `genus3` |
| `Z2Z_X2X_bell`, `zigzag_bell` | seam gates carried by Bell pairs and Bell measurements | `genus3` |

`plot.py --surface NAME` draws the logical error rate per round of each logical
qubit against `N`. `--figure` chooses the layout:

| `--figure` | Layout |
| --- | --- |
| `panels` (default) | one panel per schedule, a Z and an X row |
| `compare` | a Z and an X panel with every schedule on the same axes |
| `observables` | one figure per schedule with every observable |

The first build of a large circuit takes a while (about a minute for L = 11);
the result is kept in `.cache/`.

## Figures of the paper

The figures use `--noise_model SI1000_modular`, `--N 1 2 5 10 20 50 100`,
`p = 0.001` and the two-pass correlated decoder of PyMatching. The last two are
the defaults.

| Figure | Circuits (`make_noisy_circuit.py`) | Plot (`plot.py`) |
| --- | --- | --- |
| 7 | `--schedule lrc_nz lrc_z2z lrc_z2x --d 3 5 7 9 11 13` | `--x-axis N --schedule lrc_nz lrc_z2z lrc_z2x --observable 0 1` |
| 8 | `--schedule haug bell_pair_z2z bell_pair_meas --d 3 5 7 9 11 13` | `--x-axis N --schedule haug bell_pair_z2z bell_pair_meas --observable 0 1` |
| 9 | `--tels --P 4 --rounds d/2 --schedule bell_pair_meas`; for the comparison `--schedule bell_pair_meas` with `--rounds d/2` and with `--rounds d` | TELS curves: `--tels 4 --rounds d/2 --x-axis N --schedule bell_pair_meas --observable anyZZ anyXX` |
| 13 | `--surface genus3 --schedule Z2Z_X2X zigzag walking` | `--surface genus3` |
| 14 | `--surface genus3 --schedule Z2Z_X2X_bell` | `--surface genus3 --figure compare --schedule Z2Z_X2X_bell --legend-title ""` |
| 15 | `--surface genus2_star --schedule Z2Z_X2X zigzag` | `--surface genus2_star` |

`--pdf` saves a plot as a PDF.

## Noise models

`--noise_model` is `SI1000`, `uniform_depolarizing`, or one of them with
`_modular` appended. `--p` is the physical error rate (default 0.001).

| Noise | `SI1000` | `uniform_depolarizing` |
| --- | --- | --- |
| two-qubit depolarizing after a two-qubit gate | p | p |
| depolarizing after a one-qubit gate | p/10 | p |
| flip after a reset | 2p | p |
| flip of a measurement result | 5p | p |
| depolarizing after a measurement | p | p |
| depolarizing on a qubit that idles during a layer of gates | p/10 | p |
| in addition, if the other qubits are reset or measured in that layer | 2p | 0 |

In a `_modular` model the two-qubit noise of every gate that acts across two
modules is `N` times larger: `p_seam = N p`. `--N` takes one or more values.

## Checking and drawing circuits

```sh
# fault distance of a noisy circuit: shortest graphlike error, or with --hyperedge
# the heuristic search that includes hyperedges
uv run src/fault_distance.py \
    circuit/SI1000/lrc_z2z/circuit_remote_lattice_surgery_d5_t1_p0.001_SI1000_modular_N10.stim

# compare the noise of every SI1000_modular circuit in a directory with the plain
# model, and draw the noise of the circuits of size 3 to noise_circuit/
uv run src/noise_checker.py circuit/SI1000 --draw 3

# detecting regions of each observable and the connectivity -> figs/
uv run src/output_circuit.py --schedule bell_pair_meas --d 5
uv run src/output_circuit.py --surface genus3 --schedule zigzag --L 3

# pictures of a hyperbolic surface -> figs/
uv run src/draw_surface.py disk --surface genus3            # tiling on the Poincare disk
uv run src/draw_surface.py modules --surface genus3 --L 3   # qubit numbers of the modules
uv run src/draw_surface.py hyperbolic --surface genus3 --L 3 --schedule zigzag  # detecting regions in 3-D
uv run src/draw_surface.py connectivity --surface genus3 --L 3
```

`noise_checker.py` prints `True` for a circuit whose noise is exactly the table
above with `N p` after every CNOT between distant qubits. Schedules such as
`bell_pair_meas` and `Z2Z_X2X_bell` give their Bell pairs and Bell measurements
a layer of their own, during which the other qubits do not idle; these circuits
are reported as `False` with the ticks that differ.

Each script lists all its options with `--help`
(`plot.py --surface genus3 --help` for the hyperbolic figures).

## Output files

| File | Content |
| --- | --- |
| `circuit/SI1000/<schedule>/circuit_remote_lattice_surgery_<schedule>_d<d>_t1_p<p>_SI1000_modular_N<N>.stim` | lattice surgery circuit (`lrc_z2z` is left out of the file name) |
| `circuit/rounds_dover2/...`, `circuit/tels_P4_rounds_dover2/...` | the same with `--rounds d/2`, and with `--tels --P 4` |
| `circuit/<noise model>/<surface>/circuit_<surface>_L<L>_r<rounds>_s<schedule>_p<p>_N<N>_<noise model>.stim` | hyperbolic circuit (`Z2Z_X2X` is left out of the file name) |
| `..._without_noise.stim` | the circuit before the noise is added |
| `csv/local_lattice_surgery_SI1000.csv`, `csv/local_lattice_surgery_SI1000_tels.csv` | sinter results of lattice surgery and of TELS |
| `csv/<noise model>.csv` | sinter results of the hyperbolic codes |
| `csv/*_per_round.csv` | the same results as logical error rates per round, for all observables together and for each one |

`run_sinter.py --name NAME` writes to `csv/NAME.csv` instead, and
`plot.py --csv FILE` reads any results file.

## Using the circuits in Python

```python
import sys

sys.path.insert(0, "src")

from _module_noise import get_modules
from _noise import add_noise
from intermodule_ls.circuit_builder._circuit_builder import build_circuit, build_tels_circuit
from modular_hyperbolic._circuit_builder import make_builder

# lattice surgery between two patches, d = 5: a stim.Circuit without noise
circuit = build_circuit(5, schedule="lrc_z2z")
modules = get_modules(circuit, 5, "lrc_z2z")  # qubit -> module
noisy = add_noise(circuit, "SI1000_modular", 1e-3, modules, N=10)
print(len(noisy.shortest_graphlike_error()))  # 5

# TELS with four logical Bell pairs and d/2 rounds
tels = build_tels_circuit(3, 4, schedule="bell_pair_meas", merge_rounds=3 / 2)

# {4,8} hyperbolic code, L = 3, 7 rounds
builder = make_builder("genus3", 3, rounds=7, schedule="zigzag")
circuit = builder.build()
noisy = add_noise(circuit, "SI1000_modular", 1e-3, builder.module_of, N=10, free_links=True)
```

## Repository layout

| Path | Content |
| --- | --- |
| `src/*.py` | the scripts above |
| `src/_circuits.py` | the circuit options shared by the scripts |
| `src/_noise.py` | the noise models |
| `src/_decoders.py` | decoders for `run_sinter.py --decoder` |
| `src/intermodule_ls/circuit_builder/` | lattice surgery circuits: `_merge_<schedule>.py` for the interfaces, and `_tels.py` |
| `src/modular_hyperbolic/` | hyperbolic codes: the surfaces (`surfaces/*.toml`), the circuit builders and the drawings |

## Citation

```bibtex
@misc{hirai2026intermodule,
  title  = {Inter-Module Surface-Code Communication at Full Distance with d Noisy Links and d/2 Rounds},
  author = {Hirai, Yuga and Suzuki, Yasunari},
  year   = {2026}
}
```
