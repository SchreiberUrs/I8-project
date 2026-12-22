"""Track D, D8.3 input: is b' (Berkovits-Guillen's simplified b = Karlsson's b at r^0, r^1, REPORT-C-0006 C6.1 item 1)
equal to CK's b at r^1?  Compared as operators: the antisymmetric DD part, the trace part (1/2 A^(XY) g_XY, a scalar),
and the N-vector (tangent lambda-direction).  b0 is common (P.Sigma0).  C's conventions: CK b1 = C0004_ckb.b1_ops(c_term),
entering b with a minus sign (b = b0 - b1); Karlsson b1 = -c_term(b1a) (DD) and -1/2 sum c_term(b1b, b1c1, b1c2) (N), as in
C0005_bb.check_karlsson.  python3 -B d8_bprime.py [seed ...]"""
import os, sys, json
sys.path.insert(0, os.getcwd())
import numpy as np
from C0004_bghost import *
import C0004_ckb as CK
from C0005_bb import b1a, b1b, b1c1, b1c2

if __name__ == '__main__':
    seeds = [int(a) for a in sys.argv[1:]] or [1, 2]
    out = {'prime': P}
    for s in seeds:
        pt = Point(s); g = (-pt.CGk) % P
        res = {}
        for sl in range(2):
            Ack, uck = CK.b1_ops(pt, c_term(pt, CK.b1_piece, 1, [sl]))
            Ack, uck = (-Ack) % P, (-uck) % P                 # b = b0 - b1 (C0008 convention: A1 = -Am)
            Ak = (-1) * c_term(pt, b1a, 1, [sl]) % P
            uk = sum((-inv(2)) * c_term(pt, f, 1, [sl]) for f in (b1b, b1c1, b1c2)) % P
            anti = lambda A: (A - A.T) * inv(2) % P
            tr = lambda A: int(np.sum(((A + A.T) * inv(2) % P) * g) % P)
            dA = (anti(Ack) - anti(Ak)) % P; sA = (anti(Ack) + anti(Ak)) % P
            res[sl] = dict(DD_anti_equal=not np.any(dA), DD_anti_opposite=not np.any(sA),
                           DD_anti_ratio=sorted({rat(int(x) * inv(int(y)) % P) for x, y in zip(anti(Ack).ravel(), anti(Ak).ravel()) if y})[:4],
                           trace_ck=rat(tr(Ack)), trace_k=rat(tr(Ak)),
                           N_equal=not np.any((uck - uk) % P), N_opposite=not np.any((uck + uk) % P),
                           N_ratio=sorted({rat(int(x) * inv(int(y)) % P) for x, y in zip(uck, uk) if y})[:4])
        out[s] = res
        print(s, json.dumps(res), flush=True)
    json.dump(out, open(os.environ.get('OUT', 'd8_bprime.json'), 'w'), indent=1)
