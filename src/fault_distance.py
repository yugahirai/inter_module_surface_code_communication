"""Fault distance of a noisy circuit written by make_noisy_circuit.py.

python src/fault_distance.py circuit/intermodule_ls/rounds_d/SI1000_modular/haug/<name>.stim
python src/fault_distance.py circuit/intermodule_ls/rounds_d/SI1000_modular/haug/<name>.stim --hyperedge
"""

import argparse

import stim

parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
parser.add_argument("circuit", help="the .stim file of a noisy circuit")
parser.add_argument(
    "--hyperedge",
    action="store_true",
    help="search that includes the errors that flip more than two detectors "
    "(default: shortest graphlike error)",
)
args = parser.parse_args()

circuit = stim.Circuit.from_file(args.circuit)
if args.hyperedge:
    # larger limits search more, but take longer
    error = circuit.search_for_undetectable_logical_errors(
        dont_explore_detection_event_sets_with_size_above=6,
        dont_explore_edges_with_degree_above=6,
        dont_explore_edges_increasing_symptom_degree=True,
        canonicalize_circuit_errors=True,
    )
else:
    dem = circuit.detector_error_model(
        decompose_errors=True, ignore_decomposition_failures=True
    )
    error = dem.shortest_graphlike_error()

for fault in error:
    print(fault)
print(len(error))
