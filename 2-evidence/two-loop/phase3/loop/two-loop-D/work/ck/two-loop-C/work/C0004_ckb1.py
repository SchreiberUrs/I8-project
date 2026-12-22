"""C4.1d (track C): independent cross-check of the operator algebra with Cederwall-Karlsson's b (1212.5175 eq. 2.30),
whose b1 has a different form from Karlsson's (1412.5983 4.4a):
   b1 = -1/12 eta^-2 L1_{ab,cd} [ (l g^abcij l) eta^dk + 2/7 (l g^acijk l) eta^bd ] [ (D g_ijk D) - 24 N_[ij d_k] ].
Columns: b0 and the four pieces (X1 or X2) x (DgD or N d); r^1 identity {s,b0} + {q,b1} = 0.
"""
import os as _os, sys
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import itertools, json, time
import numpy as np
from C0004_bghost import *

CINV = (-C) % P


def gamma3_upup():
    """(g_ijk)^{alpha beta} with lower vector indices: c LL(ijk) c^T, c = C^-1 (raise both spinor indices)."""
    out = np.zeros((11, 11, 11, 32, 32), dtype=np.int64)
    for idx in itertools.combinations(AX, 3):
        M = CINV.dot(SF.LL(idx) % P).dot(CINV.T) % P
        M = M * int(ETA[idx[0]] * ETA[idx[1]] * ETA[idx[2]]) % P
        for p in itertools.permutations(range(3)):
            out[tuple(idx[q] for q in p)] = SF.psign(list(p)) * M % P
    return out


G3UU = None


def pieces(pt, slot):
    global G3UU
    if G3UU is None:
        G3UU = gamma3_upup()
    m0, m1 = pt.Ml, pt.Pl[slot]
    L1 = (np.einsum('ab,cd->abcd', m0, m1) - np.einsum('ab,cd->abcd', m1, m0)) % P
    # X1^{ab,cd;ijk} contracted: L1_{ab,cd} (l g^abcij l) eta^dk  -> T1[i,j,k] (k upper index)
    T1 = ein([('abcd', L1), ('abcij', pt.V5)], 'dij')          # [d,i,j]; eta^dk: k = d raised
    T1 = lowered(T1, (0,))                                     # now index k (upper) -> treat as k
    T1 = np.transpose(T1, (1, 2, 0)) % P                       # [i,j,k]
    # X2: L1_{ab,cd} (l g^acijk l) eta^bd
    T2 = ein([('abcb', lowered(L1, (1,))), ('acijk', pt.V5)], 'ijk')
    out = {}
    for name, T in (('X1', T1), ('X2', T2)):
        # (D g_ijk D): matrix sum_{ijk} T^{ijk} (g_ijk)^{ab}; T upper ijk, g lower ijk
        A = ein([('ijk', T), ('ijkXY', G3UU)], 'XY')
        out[name + '_DD'] = (A.T.dot(pt.ke) - A.dot(pt.ke)) % P
        # -24 N_[ij d_k]: unit antisymmetrisation; T antisymmetric in i,j? use explicit (1/3)(N_ij d_k + N_jk d_i + N_ki d_j)
        v = 0
        for (a, b, c) in (('i', 'j', 'k'), ('j', 'k', 'i'), ('k', 'i', 'j')):
            v = (v + ein([('ijk', T), (a + b + 'Z', pt.wl), (c, pt.k)], 'Z')) % P
        out[name + '_Nd'] = (-24) * inv(3) % P * v % P
    e = pt.ie * pt.ie % P
    return {n: (-1) * inv(12) % P * v % P * e % P for n, v in out.items()}


if __name__ == '__main__':
    names = ['b0', 'X1_DD', 'X1_Nd', 'X2_DD', 'X2_Nd']
    rows = []
    for seed in (1, 2, 3):
        pt = Point(seed)
        if not pt.ok:
            continue
        pcs = pieces(pt, 0)
        cols = [b0_s(pt, 0)] + [pcs[n] for n in names[1:]]
        for x in range(32):
            r = [int(c[x]) for c in cols]
            if any(r):
                rows.append(r)
    A = nmod_mat(rows, P)
    R, rk = A.rref()
    piv = [next(j for j in range(len(names)) if int(R[i, j])) for i in range(rk)]
    free = [j for j in range(len(names)) if j not in piv]
    sols = []
    for f in free:
        v = [0] * len(names); v[f] = 1
        for i, pj in enumerate(piv): v[pj] = (-int(R[i, f])) % P
        if v[0]:
            iv = inv(v[0]); sols.append({names[j]: rat(v[j] * iv) for j in range(len(names)) if v[j]})
        else:
            sols.append({names[j]: rat(v[j]) for j in range(len(names)) if v[j]})
    out = dict(prime=P, rank=rk, pivots=[names[j] for j in piv], null_space=sols,
               reading='printed 2/7 is forced (X2/X1 = 2/7 in both D and N parts); the N-part relative to the DgD part is 1/2 of the printed -24, the same factor 2 as in Karlsson b1 (D normalisation nu=1 here, nu=2 in CK); b1/b0 = -1 as for Karlsson')
    print(out)
    json.dump(out, open('C0004-ckb1.json' if P == 1048573 else 'C0004-ckb1-p2.json', 'w'), indent=1)
