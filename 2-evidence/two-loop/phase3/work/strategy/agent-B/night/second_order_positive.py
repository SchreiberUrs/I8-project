#!/usr/bin/env python3
"""Second order, leading block, inside the positive cochains (the release's kind of space).

Strategy agent B, I8 project, night task (FOLLOWUP-005, item 2).   python3 -B second_order_positive.py

Same equation as second_order_lead.py, delta_V c7 + (1/2) O2 = 0 on one form and seven vectors,
but with c7 restricted to the 67 positive cochains on one form and six vectors (positive_dims.py),
the space whose dimension equals the release's count.  Questions:
  - is O2[c4, c4] in delta_V of the positive space?  (the release's seven-leg tensor is positive)
  - are the controls O2[c2^2, c2^2] and the mixed term?
  - how many positive delta_V-cocycles are there, and are they coboundaries of positive gauge parameters?
"""
import time
import numpy as np
from ambiguity_blocks import rand_cfg, delta_V, rank, P
from positive_dims import PositiveBlock
from second_order_lead import square

def main():
    t0 = time.time(); rng = np.random.default_rng(88)
    blk = PositiveBlock(1, 6, 15); basis, hist = blk.span(rng, 500, batch=150, patience=3)
    D = len(basis); print("positive cochains (one form, six vectors, 15 momenta): dim %d   (%.0f s)" % (D, time.time() - t0), flush=True)
    cfg8 = rand_cfg(rng, D + 60, 1, 7)
    Dm = np.stack([delta_V(lambda c, t=t: blk.eval(t, blk.tables(c)), 1, 6)(cfg8) for t in basis], axis=1)
    rD = rank(Dm); print("delta_V: rank %d; positive delta_V-cocycles %d   (%.0f s)" % (rD, D - rD, time.time() - t0), flush=True)
    srcs = {"c4*c4": square("c4", "c4"), "c2sq*c2sq": square("c2sq", "c2sq"),
            "c4*c2sq + c2sq*c4": (lambda cfg: (square("c4", "c2sq")(cfg) + square("c2sq", "c4")(cfg)) % P)}
    vals = {n: f(cfg8)[:, None] for n, f in srcs.items()}
    for n, v in vals.items():
        print("   O2[%s] in delta_V of the positive space: %s" % (n, rank(np.concatenate([Dm, v], axis=1)) == rD))
    r2 = rank(np.concatenate([Dm, vals["c2sq*c2sq"], vals["c4*c2sq + c2sq*c4"]], axis=1))
    print("   rank with both control terms appended: %d against %d" % (r2, rD))
    try:
        six = PositiveBlock(1, 5, 14); b6, h6 = six.span(rng, 300)
    except ValueError:
        b6 = []
    rB = 0
    if b6:
        cfg7 = rand_cfg(rng, D + 60, 1, 6)
        rB = rank(np.stack([delta_V(lambda c, t=t: six.eval(t, six.tables(c)), 1, 5)(cfg7) for t in b6], axis=1))
    print("positive gauge parameters (one form, five vectors, 14 momenta): dim %d, rank of delta_V %d" % (len(b6), rB))
    print("seconds: %.0f" % (time.time() - t0))

if __name__ == "__main__":
    main()
