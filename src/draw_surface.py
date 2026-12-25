"""Pictures of a modular hyperbolic surface code, written to figs/.

python src/draw_surface.py disk --surface genus3           # the tiling on the disk
python src/draw_surface.py modules --surface genus3 --L 3  # the qubits of the modules
python src/draw_surface.py hyperbolic --surface genus3 --L 3 --schedule zigzag
python src/draw_surface.py connectivity --surface genus3 --L 3

Each command lists its options with --help.
"""

import ast

import fire
import stim

import _export as export
from _circuits import round_count
from modular_hyperbolic import _export as surface_export
from modular_hyperbolic import _export3d as export3d
from modular_hyperbolic._circuit_builder import make_builder
from modular_hyperbolic._export_disk import export_png
from modular_hyperbolic._hyperbolic_builder import DEFAULT_SCHEDULE


def disk(surface="genus3", L=3, pdf=False, rotate=0):
    """The squares of the surface on the Poincare disk, with L x L data qubits each."""
    path = export_png(surface, L, pdf, rotate)
    print(path.with_suffix(".pdf") if pdf else path)


def modules(surface="genus3", L=3, gap=None):
    """The qubits of the modules and their numbers, flat and on the 3-D surface."""
    b = make_builder(surface, L, gap=gap)
    print(surface_export.plot_modules(L, b.gap, b.surface, b.sites))
    print(surface_export.plot_qubit_map(L, b.gap, b.surface, b.sites))
    allocation = stim.Circuit()
    for n in sorted(b.coords):
        allocation.append("QUBIT_COORDS", [n], b.coords[n])
    print(export.write_diagram(allocation, f"modules_{surface}_L{L}_gap{b.gap}"))
    if b.surface.model is None:
        print(f"(no 3-D model for {surface}: skipping the 3-D view)")
    else:
        print(export3d.save_modules_html(L, b.gap, b.surface, b.sites))


def hyperbolic(
    surface="genus3",
    L=3,
    rounds="2L+1",
    schedule=DEFAULT_SCHEDULE,
    step=0,
    manual="",
    flow_start=None,
    placement="ul",
    fmt="threejs",
):
    """The circuit: a check that its detectors are deterministic, its diagram, and
    the 3-D views of the detecting regions at each tick of round `step`.

    manual: more detectors, e.g. "[[(72, 0), (72, 2)]]": the product of the
    measurements of qubit 72 (or of the qubit at (x, y)) in the rounds 0 and 2.
    fmt: threejs or plotly.
    """
    if isinstance(manual, str):
        manual = ast.literal_eval(manual) if manual else []
    b = make_builder(
        surface,
        L,
        round_count(str(rounds), L),
        schedule,
        placement=placement,
        flow_start=flow_start,
        manual_detectors=manual,
    )
    c = b.build()

    samples = c.compile_detector_sampler().sample(256)
    for terms, d in b.manual_ids.items():
        state = "NOT deterministic" if samples[:, d].any() else "deterministic"
        print(f"manual detector D{d} {list(terms)}: {state}")
    nondeterministic = int(samples.any(axis=0).sum())
    print(
        f"qubits={c.num_qubits} rounds={b.rounds} detectors={c.num_detectors} "
        f"(nondeterministic: {nondeterministic}) observables={c.num_observables} "
        f"(Z and X of logical basis: {', '.join(b.surface.logical_z)})"
    )

    name = f"hyperbolic_{surface}_L{L}"
    if schedule != DEFAULT_SCHEDULE:
        name += f"_{schedule}"
    print(export.write_diagram(c, name))
    if b.surface.model is None:
        print(f"(no 3-D model for {surface}: skipping the 3-D detector views)")
        return
    ends = surface_export.measurement_ticks(c)
    first = 0 if step == 0 else ends[step - 1] + 1
    for tick in range(first, ends[step] + 1):
        path = f"{name}_round{step}/tick{tick:02d}"
        print(export3d.save_hyperbolic_html(b, c, path, tick, fmt=fmt))


def connectivity(surface="genus3", L=3, gap=None, placement="ul"):
    """The CNOT couplers of the circuit and the graph of the modules."""
    b = make_builder(surface, L, gap=gap, placement=placement)
    name = f"connectivity_{surface}_L{L}_{placement}"
    print(surface_export.plot_connectivity(b, b.build(), name))


if __name__ == "__main__":
    commands = (disk, modules, hyperbolic, connectivity)
    fire.Fire({command.__name__: command for command in commands})
