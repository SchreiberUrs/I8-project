#!/usr/bin/env python3
"""Validation of the antibracket of cochains.py.   python3 -B s0b_validate.py

V1. With the cubic c3 in the first argument the bracket must be the differential of the night scripts:
        B(c3, f) + (-1)^v B(f, c3) = delta_V f + delta_F f        (v = number of vectors of f)
    on random symmetrized monomial cochains f of several types, both parities of v.
    Controls: the same with the wrong sign (-1)^(v+1), and with the pairing rescaled by 2.
V2. B(c5, c5) in the block with one form must be the source O2[c4, c4] of night/second_order_lead.py,
    whose normalization was fixed by the Moyal ratio 3/5.
V3. The first-order class must be closed for the bracket: (c3, c5) = 0 in all blocks at six legs.
"""
import pickle, time
import numpy as np
from cochains import *
from second_order_lead import square

def main():
    t0 = time.time(); rng = np.random.default_rng(707); B = 4
    print("V1. (c3, f) against the differential")
    allok = True
    for (a, v, d) in ((1, 3, 7), (1, 4, 8), (2, 3, 11), (3, 2, 9), (0, 6, 11), (2, 4, 12), (4, 1, 12), (3, 4, 16), (5, 2, 17)):
        blk = Block(a, v, d); ok = bad = ctl1 = ctl2 = n = 0
        while n < 3:
            terms = blk.sym_terms(blk.random_mono(rng))
            if not terms: continue
            f = lambda cfg, terms=terms, blk=blk: blk.eval(terms, blk.tables(cfg))
            # block (a, v + 1): delta_V
            cfg = rand_cfg(rng, B, a, v + 1)
            lhs1 = sew(c3_12, (1, 2), f, (a, v))(cfg); lhs2 = sew(f, (a, v), c3_12, (1, 2))(cfg)
            rhs = delta_V(f, a, v)(cfg)
            good = not ((lhs1 + (-1) ** v * lhs2 - rhs) % P).any()
            if rhs.any() or lhs1.any() or lhs2.any():
                ctl1 += int(not ((lhs1 - (-1) ** v * lhs2 - rhs) % P).any())       # wrong relative sign
                ctl2 += int(not ((2 * lhs1 + 2 * (-1) ** v * lhs2 - rhs) % P).any())  # pairing rescaled
            # block (a + 2, v - 1): delta_F
            if v >= 1:
                cfg2 = rand_cfg(rng, B, a + 2, v - 1)
                l3 = sew(c3_30, (3, 0), f, (a, v))(cfg2); r3 = delta_F(f, a, v)(cfg2)
                good &= not ((l3 - r3) % P).any()
            n += 1; ok += int(good); bad += int(not good)
        allok &= (bad == 0)
        print("   type (%d forms, %d vectors), degree %2d: agreement for %d of %d cochains; controls passing (must be 0%s): wrong sign %d, rescaled %d" % (a, v, d, ok, n, "; without forms the sign control is empty" if a == 0 else "", ctl1, ctl2), flush=True)
    print("   V1 %s   (%.0f s)" % ("PASSED" if allok else "FAILED", time.time() - t0))
    c5 = Cochain.load(pickle.load(open("c5.pkl", "rb")))
    f1, f3, f5 = c5.fun(1), c5.fun(3), c5.fun(5)
    print("V2. B(c5, c5), one form, against the leading-block source of the night scripts")
    cfg = rand_cfg(rng, B, 1, 7)
    new = sew(f1, (1, 4), f1, (1, 4))(cfg); old = square("c4", "c4")(cfg)
    print("   nonzero: %s; equal: %s; equal to twice or half (controls, must be False): %s, %s" % (bool(old.any()), not ((new - old) % P).any(), not ((new - 2 * old) % P).any(), not ((2 * new - old) % P).any()), flush=True)
    print("V3. (c3, c5) = 0 at six legs")
    for A in (1, 3, 5):
        cfg = rand_cfg(rng, B, A, 6 - A)
        tot = delta_V(c5.fun(A), A, 5 - A)(cfg) if 5 - A >= 0 else 0
        if A >= 3: tot = (tot + delta_F(c5.fun(A - 2), A - 2, 7 - A)(cfg)) % P
        part = delta_V(c5.fun(A), A, 5 - A)(cfg)
        print("   block with %d forms: (delta c5) = 0: %s   [delta_V part alone nonzero: %s]" % (A, not tot.any(), bool(part.any())))
    print("seconds: %.0f" % (time.time() - t0))

if __name__ == "__main__":
    main()
