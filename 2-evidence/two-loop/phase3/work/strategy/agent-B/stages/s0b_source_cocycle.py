#!/usr/bin/env python3
"""The second-order source O2 = B(c5, c5) in all blocks, and its cocycle property at nine legs.

Strategy agent B, I8 project, stage S0b.   python3 -B s0b_source_cocycle.py

O2 by number of forms at eight legs (B(f, g) = 0 when g has no vector leg):
    O2[1] = B(c5_1, c5_1)
    O2[3] = B(c5_1, c5_3) + B(c5_3, c5_1)
    O2[5] = B(c5_3, c5_3) + B(c5_5, c5_1)
    O2[7] = B(c5_5, c5_3)
Check (the Jacobi identity; it tests the sewing in the higher blocks before c7 enters):
    delta_V O2[A] + delta_F O2[A-2] = 0   at nine legs, A = 1, 3, 5, 7, 9.
Control: the same with the mixed terms weighted wrongly (c5_3 doubled in O2).
"""
import pickle, time
import numpy as np
from cochains import *

def source(c5, w3=1):
    f1, f3, f5 = c5.fun(1), c5.fun(3, w3), c5.fun(5)
    zero = lambda cfg: np.zeros(cfg[0].shape[0], dtype=np.int64)
    return {1: sew(f1, (1, 4), f1, (1, 4)),
            3: add(sew(f1, (1, 4), f3, (3, 2)), sew(f3, (3, 2), f1, (1, 4))),
            5: add(sew(f3, (3, 2), f3, (3, 2)), sew(f5, (5, 0), f1, (1, 4))),
            7: sew(f5, (5, 0), f3, (3, 2)),
            9: zero, -1: zero}

def main():
    t0 = time.time(); rng = np.random.default_rng(808); B = 2
    c5 = Cochain.load(pickle.load(open("c5.pkl", "rb")))
    O2 = source(c5); bad = source(c5, w3=2)
    for A in (1, 3, 5, 7):
        v = O2[A](rand_cfg(rng, B, A, 8 - A))
        print("O2[%d] (%d forms, %d vectors): nonzero %s" % (A, A, 8 - A, bool(v.any())), flush=True)
    for A in (1, 3, 5, 7, 9):
        cfg = rand_cfg(rng, B, A, 9 - A)
        def dO(S):
            tot = np.zeros(B, dtype=np.int64); parts = []
            if A <= 7:
                p = delta_V(S[A], A, 8 - A)(cfg); tot = (tot + p) % P; parts.append(bool(p.any()))
            if A >= 3:
                p = delta_F(S[A - 2], A - 2, 10 - A)(cfg); tot = (tot + p) % P; parts.append(bool(p.any()))
            return tot, parts
        tot, parts = dO(O2); totb, _ = dO(bad)
        print("nine legs, %d forms: delta O2 = 0: %s   [parts nonzero: %s]   control with c5_3 doubled, must be False: %s   (%.0f s)"
              % (A, not tot.any(), parts, not totb.any(), time.time() - t0), flush=True)
    print("seconds: %.0f" % (time.time() - t0))

if __name__ == "__main__":
    main()
