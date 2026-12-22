#!/usr/bin/env python3
"""The second-order equation of the twisted deformation in all blocks.

Strategy agent B, I8 project, stage S0b, item 1.   python3 -B s0b_second_order.py [points]

Master equation (S, S) = 0 for S = c3 + b c5 + b^2 c7 + ..., at order b^2 and eight legs:
    delta_V c7[A] + delta_F c7[A-2] + O2[A] = 0,     A = 1, 3, 5, 7 forms,
with O2 = B(c5, c5) as in s0b_source_cocycle.py.
c5: the first-order class (c5.pkl).  c7: the solution of the ten Ward equations on the positive
spaces, with its scale fixed in the block A = 1 (c7.pkl).  The blocks A = 3, 5, 7 are the test:
nothing in them was fitted.
Controls: the three parts are evaluated separately, and the combination
    delta_V c7[A] + lam * delta_F c7[A-2] + mu * O2[A]
is tested for lam, mu in {1, -1, 2, 1/2}; it may vanish for (1, 1) only.
"""
import sys, pickle, time
import numpy as np
from cochains import *
from s0b_source_cocycle import source

def main():
    t0 = time.time(); rng = np.random.default_rng(909); B = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    c5 = Cochain.load(pickle.load(open("c5.pkl", "rb"))); c7 = Cochain.load(pickle.load(open("c7.pkl", "rb")))
    O2 = source(c5); half = pow(2, P - 2, P)
    print("merged terms of c7 by block: %s" % {a: len(c7.blocks[a][1]) for a in sorted(c7.blocks)}, flush=True)
    verdict = {}
    for A in (1, 3, 5, 7):
        cfg = rand_cfg(rng, B, A, 8 - A)
        dv = delta_V(c7.fun(A), A, 7 - A)(cfg)
        df = delta_F(c7.fun(A - 2), A - 2, 9 - A)(cfg) if A >= 3 else np.zeros(B, dtype=np.int64)
        o2 = O2[A](cfg)
        defect = (dv + df + o2) % P
        combos = [(lam, mu) for lam in (1, P - 1, 2, half) for mu in (1, P - 1, 2, half)
                  if not ((dv + lam * df % P + mu * o2 % P) % P).any()]
        name = {1: "1", P - 1: "-1", 2: "2", half: "1/2"}
        verdict[A] = not defect.any()
        print("eight legs, %d forms and %d vectors, %d random points:" % (A, 8 - A, B))
        print("   parts nonzero: delta_V c7[%d] %s, delta_F c7[%d] %s, O2[%d] %s" % (A, bool(dv.any()), A - 2, bool(df.any()), A, bool(o2.any())))
        print("   delta_V c7 + delta_F c7 + O2 = 0: %s" % verdict[A])
        print("   combinations (lam, mu) that vanish: %s   (%.0f s)" % ([(name[l], name[m]) for l, m in combos], time.time() - t0), flush=True)
    print("RESULT: second-order equation holds in the blocks %s; fails in %s" % ([A for A in verdict if verdict[A]], [A for A in verdict if not verdict[A]]))
    print("seconds: %.0f" % (time.time() - t0))

if __name__ == "__main__":
    main()
