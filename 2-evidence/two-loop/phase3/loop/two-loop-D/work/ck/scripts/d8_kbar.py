"""Track D, INSTR-D-0008 (D8.2 iii): Kbar b = 0, Kbar = lbar . d/dr, for CK's b (C0004_ckb normalisation).
b_p is r-homogeneous of degree p and alternating-multilinear in its r-slots (C's c_term/alt_slots), so Kbar b_p is p times
b_p with one slot replaced by lbar (lbar lies in R_lbar since lbar is pure).  Checked: the DD matrix and N-vector of b1, the
(omega g D) matrix of b2 = sum of CK's five T-structures with their printed weights, and the (omega g omega) matrix of
b3 = U1 - 9 U2, all with slot 0 = lbar, at generic points; control: the same objects with generic slots are nonzero.
Run from a copy of C's work directory: python3 -B d8_kbar.py [seed ...]"""
import os, sys, json
sys.path.insert(0, os.getcwd())
import numpy as np
from C0004_bghost import *
import C0004_ckb as CK
from C0005_bcheck import XPoint


def pieces(pt):
    K1 = c_term(pt, CK.b1_piece, 1, [0])
    A, u = CK.b1_ops(pt, K1)
    out = dict(b1_DD=A, b1_N=u)
    for n, f, a, b in CK.TS:                       # each b2 structure separately (weight-independent)
        out['b2_' + n] = CK.dn(c_term(pt, f, 2, [0, 1]))
    for n, f, a, b in CK.US:                       # each b3 structure separately
        S = CK.contract(c_term(pt, f, 3, [0, 1, 2]))
        out['b3_' + n] = (S + S.T) % P
    return out


if __name__ == '__main__':
    seeds = [int(a) for a in sys.argv[1:]] or [1, 2]
    out = {'prime': P}
    for s in seeds:
        pt0 = Point(s)
        gen = pieces(XPoint(pt0.lam, pt0.lb, pt0.sl, pt0.k))
        kb = pieces(XPoint(pt0.lam, pt0.lb, [pt0.lb] + pt0.sl[1:], pt0.k))
        out[s] = {name: dict(generic_nonzero=int(np.count_nonzero(gen[name] % P)), with_slot_lbar_nonzero=int(np.count_nonzero(kb[name] % P)))
                  for name in gen}
        print(s, out[s], flush=True)
    json.dump(out, open(os.environ.get('OUT', 'd8_kbar.json'), 'w'), indent=1)
