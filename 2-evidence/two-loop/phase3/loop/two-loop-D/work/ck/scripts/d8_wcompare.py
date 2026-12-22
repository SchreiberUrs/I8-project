"""Track D, D8.3 input: sign conventions of b (CK, C0004_ckb) and b' (Karlsson = BG at r^1, C0004_bghost) relative to the
common b0.  W = 2 A_a g V + (u.d_lambda) V computed for both with each script's own (A, u) convention as used in C0005_bb
(CK: b1_ops; Karlsson: check_karlsson).  Reports W_CK / W_K componentwise (a constant ratio +-1 fixes the relative sign).
python3 -B d8_wcompare.py [seed ...]"""
import os, sys, json
sys.path.insert(0, os.getcwd())
import numpy as np
from C0004_bghost import *
import C0004_ckb as CK
from C0005_bb import b0_vec_at, deriv_interp, b1a, b1b, b1c1, b1c2

def W_of(pt, A, u):
    N, eta = b0_vec_at(pt.lam, pt.Ml, pt.k)
    V = N * inv(eta) % P
    gV = (-pt.CGk).dot(V) % P
    Aa = (A - A.T) * inv(2) % P
    return (2 * Aa.dot(gV) + deriv_interp(pt.lam, u, pt.Ml, pt.k)) % P

if __name__ == '__main__':
    out = {'prime': P}
    for s in [int(a) for a in sys.argv[1:]] or [1, 2]:
        pt = Point(s); res = {}
        for sl in range(2):
            A, u = CK.b1_ops(pt, c_term(pt, CK.b1_piece, 1, [sl]))
            Wck = W_of(pt, A, u)
            Ak = (-1) * c_term(pt, b1a, 1, [sl]) % P
            uk = sum((-inv(2)) * c_term(pt, f, 1, [sl]) for f in (b1b, b1c1, b1c2)) % P
            Wk = W_of(pt, Ak, uk)
            ratios = sorted({rat(int(x) * inv(int(y)) % P) for x, y in zip(Wck, Wk) if y})
            res[sl] = dict(ratios=ratios[:5], nzero_ck=int(np.count_nonzero(Wck)), nzero_k=int(np.count_nonzero(Wk)))
        out[s] = res; print(s, res, flush=True)
    json.dump(out, open(os.environ.get('OUT', 'd8_wcompare.json'), 'w'), indent=1)


def qvec(pt, A, u):
    """D-vector of {q, r(A DD + u.d_lambda)} up to an overall convention: 2 A_a kappa + u, kappa = lambda.g"""
    g = (-pt.CGk) % P
    kap = pt.lam.dot(g) % P
    Aa = (A - A.T) * inv(2) % P
    return (2 * Aa.dot(kap) + u) % P, (2 * Aa.dot(kap) - u) % P


def qcompare(seeds):
    out = {}
    for s in seeds:
        pt = Point(s); res = {}
        for sl in range(2):
            A, u = CK.b1_ops(pt, c_term(pt, CK.b1_piece, 1, [sl]))
            Ak = (-1) * c_term(pt, b1a, 1, [sl]) % P
            uk = sum((-inv(2)) * c_term(pt, f, 1, [sl]) for f in (b1b, b1c1, b1c2)) % P
            p1, m1 = qvec(pt, A, u); p2, m2 = qvec(pt, Ak, uk)
            res[sl] = dict(plus_equal=not np.any((p1 - p2) % P), plus_opposite=not np.any((p1 + p2) % P),
                           minus_equal=not np.any((m1 - m2) % P), minus_opposite=not np.any((m1 + m2) % P))
        out[s] = res
    return out
