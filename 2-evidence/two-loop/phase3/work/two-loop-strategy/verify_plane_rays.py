"""Nine-plane maximal soft-ray controls. Read-only reuse of B5's frozen fibre algebra."""
import argparse
import os
from pathlib import Path
import sys
from time import perf_counter

sys.dont_write_bytecode = True
for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"

parser = argparse.ArgumentParser()
parser.add_argument("sector", choices=("3210", "3111", "3300", "3321"))
parser.add_argument("--ranks", action="store_true")
parser.add_argument("--prime", type=int, default=1009)
args = parser.parse_args()
kinds = ["zero", "small", "mid", "large"]
legs = tuple(kinds[int(x)] for x in args.sector)
os.environ["I8_TATE_LEGS"] = ",".join(legs)
os.environ["I8_TATE_PRIME"] = str(args.prime)
track_work = Path(__file__).resolve().parents[2] / "loop" / "two-loop-B" / "work"
sys.path.insert(0, str(track_work))

import B5_soft_sixscreen as model
from B5_soft_sixplane_ranks import weyl_h
import numpy as np
from flint import nmod_mat

# Normal is the first split pair. The tangent five have the last two pairs and the zero weight.
model.T2 = (1, 2, 4, 5, 6)
plane = model.Fibre(5)
p = model.P
expected = {"zero": [1], "small": [5, 8, 1], "mid": [15, 40, 28, 8],
            "large": [5, 40, 67, 56]}
for k in set(legs):
    assert [len(plane.m(k, d).weights) for d in range(len(expected[k]))] == expected[k]


def rank_rows(rows, ncols):
    """Incremental row space over the prime field. Zero rows are omitted."""
    pivots = np.empty((0, ncols), dtype=np.int64)
    for arr in rows:
        active = np.flatnonzero(np.any(arr, axis=1))
        for start in range(0, len(active), 192):
            sub = arr[active[start:start + 192]]
            mat = nmod_mat(np.vstack((pivots, sub)).tolist(), p)
            reduced, rank = mat.rref()
            if rank == ncols:
                return rank
            pivots = np.asarray(reduced.tolist()[:rank], dtype=np.int64).reshape(rank, ncols)
    return len(pivots)


def blocks(g, size, slices):
    for target in model.configs(g + 1):
        dims = plane.data(target)[1]
        block = np.zeros((int(np.prod(dims)), size), dtype=np.int64)
        for slot, depth in enumerate(target):
            if not depth:
                continue
            source = list(target)
            source[slot] -= 1
            source = tuple(source)
            columns = slices[source]
            if columns.start != columns.stop:
                x = plane.eval(source, g)
                block[:, columns] = plane.apply(source, None, x, slot)
        yield block


def ordinary_spectrum():
    dims, ranks = [], []
    for g in (1, 2, 3):
        terms = model.configs(g)
        ghosts = model.ghosts(g, 5)
        exact = sum(weyl_h(plane, d, a) for d in terms for a, _ in ghosts)
        dims.append(exact)
        print("ghost degree", g, "Weyl dimension", exact, flush=True)
        if args.ranks and g <= 2:
            size, slices = plane.base(g)
            assert size == exact
            rank = rank_rows(blocks(g, size, slices), size)
            ranks.append(rank)
            print("map rank modulo", p, rank, flush=True)
    if ranks:
        residual = dims[1] - sum(ranks)
        print("rational cohomology upper bound", residual, flush=True)
        assert residual >= 0


if __name__ == "__main__":
    start = perf_counter()
    if args.sector == "3321":
        from collections import Counter
        from itertools import product
        from B5_soft_mixed_shift import Mixed, run
        mix = Mixed(legs, 5)
        width = 0
        for d in mix.ds(mix.degree):
            joint = Counter({(0, 0, 0): 1})
            for i in range(4):
                sub = Counter(map(tuple, mix.module(d, i).weights))
                merged = Counter()
                for a, ca in joint.items():
                    for b, cb in sub.items():
                        merged[tuple(x+y for x, y in zip(a, b))] += ca*cb
                joint = merged
            for perm, perm_sign in [((3, 1), 1), ((1, 3), -1)]:
                for x, y in product((1, -1), repeat=2):
                    width += perm_sign*x*y*joint[(0, 3-x*perm[0], 1-y*perm[1])]
        print("one-shift Weyl middle dimension", width, flush=True)
        if args.ranks:
            run(legs, 5)
    else:
        ordinary_spectrum()
    print("elapsed seconds", round(perf_counter() - start, 3), flush=True)

