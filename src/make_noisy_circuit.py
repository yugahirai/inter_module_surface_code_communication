"""Build the circuits and write them, without and with noise, to circuit/.

python src/make_noisy_circuit.py --schedule lrc_z2z bell_pair_meas --d 3 5 7 \
    --noise_model SI1000_modular --N 1 10 100
python src/make_noisy_circuit.py --surface genus3 --schedule zigzag walking --L 5 \
    --rounds 2L --N 1 10 100
"""

import argparse
import itertools
from functools import partial
from multiprocessing import Pool

from tqdm import tqdm

from _circuits import add_circuit_options, build, number_list, read_circuit_options
from _noise import MODULAR_SUFFIX, NOISE_MODELS, add_noise


def write_circuits(args, task):
    built = build(args, *task)
    path = built.path(args.noise_model)
    path.parent.mkdir(parents=True, exist_ok=True)
    built.circuit.to_file(path)
    for N, p in itertools.product(args.N, args.p):
        noisy = add_noise(
            built.circuit, args.noise_model, p, built.modules, N, built.free_links
        )
        noisy.to_file(built.path(args.noise_model, p, N))


def parse_args():
    parser = argparse.ArgumentParser(description="Generate the noisy circuits.")
    add_circuit_options(parser)
    parser.add_argument(
        "--noise_model",
        "--noise-model",
        choices=NOISE_MODELS,
        help="default: SI1000; with --surface: SI1000_modular",
    )
    parser.add_argument(
        "--N",
        nargs="+",
        type=number_list(float),
        help="seam CNOT noise factors of the _modular noise models, e.g. --N 50 100 "
        "(default: 10; with --surface: 1 10)",
    )
    parser.add_argument(
        "--p",
        nargs="+",
        type=number_list(float),
        default=[[1e-3]],
        help="physical error rates (default: 0.001)",
    )
    parser.add_argument("--num_workers", "--num-workers", type=int, default=7)
    args = read_circuit_options(parser)
    if args.noise_model is None:
        args.noise_model = "SI1000_modular" if args.surface else "SI1000"
    if args.N is None:
        args.N = [[1.0, 10.0]] if args.surface else [[10.0]]
    # without a seam factor the circuit is written once
    args.N = sum(args.N, []) if args.noise_model.endswith(MODULAR_SUFFIX) else [1.0]
    args.p = sum(args.p, [])
    return args


def main():
    args = parse_args()
    with Pool(args.num_workers) as pool:
        work = pool.imap_unordered(partial(write_circuits, args), args.tasks)
        for _ in tqdm(work, total=len(args.tasks)):
            pass


if __name__ == "__main__":
    main()
