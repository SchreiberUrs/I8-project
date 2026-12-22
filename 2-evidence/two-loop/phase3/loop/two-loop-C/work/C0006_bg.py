"""C6.1 (track C): the Berkovits-Guillen simplified D=11 b-ghost (arXiv 1703.05116 eq. 3.6-3.8) at order r^1, in the
conventions of C0004/C0005, and {b0, b1} for it.
  Sigma0^i = 1/2 eta^-1 (lb g_ab lb)(l g^ab g^i D)            [D-vector v^i = 1/2 eta^-1 M_ab G^i G^a G^b lambda]
  b = P_i Sigma^i - (2/eta)(lb g_ac r)(l g^aj l) Sigma_j Sigma^c - (1/eta)(lb r)(l g^jk l) Sigma_j Sigma_k     (3.8)
  r^1 part: DD pieces A1 (first term) and A2 (second term) from Sigma0 Sigma0, and the N-pieces of P.Sigma (3.6), which
  have the index structure of Karlsson's b1b, b1c1, b1c2 (C0004_bghost).
Checks (free coefficients): {q, b1} + {s, b0} = 0 (b0 = P.Sigma0); the solution's A1:A2 ratio and N-piece weights; then
{b0, b1_BG} = r W.D with W = 2 A g V + (u.d)V (C0005_bb), compared with Karlsson's and CK's W.
"""
import os as _os, sys
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import json, itertools, time
import numpy as np
from C0004_bghost import *
import C0004_ckb as CK
from C0005_bb import b0_vec_at, deriv_interp


def sigma0_vecs(pt):
    """v^i (upper i): D-vectors of Sigma0^i, i = 0..10."""
    out = []
    for i in AX:
        v = np.zeros(32, dtype=np.int64)
        for a, b in itertools.permutations(AX, 2):
            if pt.Ml[a, b]:
                v = (v + int(pt.Ml[a, b]) * (G[i].dot(G[a]).dot(G[b]).dot(pt.lam) % P)) % P
        out.append(v * inv(2) % P * pt.ie % P)
    return out


def bg_DD(pt, s):
    """A1, A2 (32x32, D_X D_Y order) at r-slot s, BG weights included (-2/eta, -1/eta)."""
    v = sigma0_vecs(pt)
    vl = [ETA[j] * v[j] % P for j in AX]                     # Sigma_j (lower j)
    Pl = pt.Pl[s]                                              # (lb g_ac r) lower
    A1 = np.zeros((32, 32), dtype=np.int64)
    for a in AX:
        for c in AX:
            if Pl[a, c] == 0:
                continue
            for j in AX:
                cf = int(Pl[a, c]) * int(pt.Ll[a, j]) % P
                if cf:
                    A1 = (A1 + cf * np.outer(vl[j], v[c])) % P
    A1 = (-2) * pt.ie % P * A1 % P
    lbr = int((-pt.lb.dot(C).dot(pt.sl[s])) % P)               # (lb r), even form k = 0
    A2 = np.zeros((32, 32), dtype=np.int64)
    for j in AX:
        for k in AX:
            cf = int(pt.Ll[j, k])
            if cf:
                A2 = (A2 + cf * np.outer(vl[j], vl[k])) % P
    A2 = (-1) * pt.ie % P * lbr % P * A2 % P
    return A1, A2


def antisym(A):
    return (A - A.T) * inv(2) % P


def r1_rows(pt, s):
    """columns: b0 (s-part), A1, A2, b1b, b1c1, b1c2 ; rows = D-vector components of {q,b1} + {s,b0}."""
    ke = pt.ke
    A1, A2 = bg_DD(pt, s)
    cols = [b0_s(pt, s)]
    for A in (A1, A2):
        Aa = antisym(A)
        cols.append((Aa.T.dot(ke) - Aa.dot(ke)) % P)
    for f in (b1b, b1c1, b1c2):
        cols.append(c_term(pt, f, 1, [s]))
    return [[int(c[x]) for c in cols] for x in range(32)]


def solve(rows, names):
    A = [r for r in rows if any(r)]
    R, rk = nmod_mat(A, P).rref()
    piv = [next(j for j in range(len(names)) if int(R[i, j])) for i in range(rk)]
    free = [j for j in range(len(names)) if j not in piv]
    sols = []
    for f in free:
        v = [0] * len(names); v[f] = 1
        for i, pj in enumerate(piv):
            v[pj] = (-int(R[i, f])) % P
        if v[0]:
            iv = inv(v[0]); v = [x * iv % P for x in v]
        sols.append({names[j]: rat(v[j]) for j in range(len(names)) if v[j]})
    return rk, sols


def fr(x):
    return (int(x.split('/')[0]) * inv(int(x.split('/')[1])) if '/' in x else int(x)) % P


if __name__ == '__main__':
    names = ['b0', 'A1', 'A2', 'b1b', 'b1c1', 'b1c2']
    rows = []
    for seed in (1, 2, 3):
        pt = Point(seed)
        rows += r1_rows(pt, 0) + r1_rows(pt, 1)
    rk, sols = solve(rows, names)
    out = dict(prime=P, r1_fit=dict(rank=rk, null_space=sols))
    print(out)
    sol = sols[0]
    c = {n: fr(sol.get(n, '0')) for n in names}
    # {b0, b1_BG} and comparisons
    comp = {}
    for seed in (1, 2):
        pt = Point(seed)
        N, eta = b0_vec_at(pt.lam, pt.Ml, pt.k)
        V = N * inv(eta) % P
        gV = (-pt.CGk).dot(V) % P
        res = {}
        for s in range(2):
            A1, A2 = bg_DD(pt, s)
            Abg = antisym((c['A1'] * A1 + c['A2'] * A2) % P)
            ubg = sum(c[n] * c_term(pt, f, 1, [s]) for n, f in (('b1b', b1b), ('b1c1', b1c1), ('b1c2', b1c2))) % P
            Wbg = (2 * Abg.dot(gV) + deriv_interp(pt.lam, ubg, pt.Ml, pt.k)) % P
            # Karlsson b1a (solution -1 relative to b0 = 1 in C0004 units) compared with BG's DD part
            Ak = antisym((-1) * c_term(pt, b1a, 1, [s]) % P)
            same_DD = bool(not np.any((Abg - Ak) % P))
            rkDD = nmod_mat([[int(x) for x in Abg.flatten()], [int(x) for x in Ak.flatten()]], P).rank()
            res[s] = dict(W_bg_nonzero=int(np.count_nonzero(Wbg)), kappa_W_bg=int(pt.ke.dot(Wbg) % P),
                          bg_DD_equals_karlsson_b1a=same_DD, rank_bgDD_karlssonDD=rkDD)
        comp[seed] = res
    out['b0_b1_for_BG'] = comp
    print(json.dumps(out, indent=1))
    json.dump(out, open('C0006-bg.json' if P == 1048573 else 'C0006-bg-p2.json', 'w'), indent=1)
