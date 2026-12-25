"""Draw circuits and their connectivity to figs/.

python src/output_circuit.py --schedule haug --d 5 --rounds d/2
python src/output_circuit.py --surface genus2_star --L 5 --rounds 2L
"""

import argparse

import _export as export
from _circuits import add_circuit_options, build, read_circuit_options
from modular_hyperbolic import _export as surface_export

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    add_circuit_options(parser)
    parser.add_argument(
        "--ticks_per_row",
        "--ticks-per-row",
        type=int,
        default=8,
        help="ticks in one row of a diagram; 0 leaves the layout to stim",
    )
    args = read_circuit_options(parser)
    for schedule, size, rule in args.tasks:
        built = build(args, schedule, size, rule)
        export.export_diagrams(built.circuit, built.label, args.ticks_per_row or None)
        if built.builder:
            name = f"connectivity_{built.label}"
            surface_export.plot_connectivity(built.builder, built.circuit, name)
        else:
            export.export_connectivity(
                built.circuit, size, built.label, schedule, args.tels
            )
