"""C8.1 erratum check (track C): normal D^I supplied by b0, R1 and b1a on A's line, with the verified conventions.

C0005_zeromodes.operator_saturation built the b0 D-vector as sum M^{ab} k_i G^i G^a G^b lambda with the *upper* M
(and R1 with mixed index positions), while the operator identities Q(bU) = 0 (C0005_bcheck) and
(lambda g lambda) Q(R^a U) = 0 (C0005_sfcalc) were verified with b0_vec(pt, M_lowered / eta) and V1num(P^{ab}(r)).
Here: normal directions (modulo T_lambda = span{lambda, G^aG^b lambda}, dim 23, = span of the U columns) reached on
lambda(t) = e0 + t e7, lbar = e31 + e24, by (i) the verified b0 for the five cut-line momenta, (ii) the same with the
upper M (C0005's variant), (iii) the R1 family over a basis of R_lbar, (iv) the b1a DD rows/columns.
"""
import os as _os, sys
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import json
import numpy as np
from C0004_bghost import *
from C0005_bcheck import XPoint, b0_vec
from C0005_sfcalc import R_tensors
import C0004_ckb as CK
import C0005_zeromodes as ZM
import physical_gravitino_cut as fx


def unit(i):
    e = np.zeros(32, dtype=np.int64); e[i] = 1
    return e


def Tspan(lam):
    return [lam % P] + [G[a].dot(G[b]).dot(lam) % P for a in range(11) for b in range(a + 1, 11)]


def nrank(lam, vs):
    T = Tspan(lam)
    r0 = nmod_mat([list(map(int, v)) for v in T], P).rank()
    return nmod_mat([list(map(int, v)) for v in T + vs], P).rank() - r0, r0


def rbasis(lb):
    rows = [[int(x) for x in (lb.astype(object).dot(C.astype(object)).dot(G[a].astype(object)) % P)] for a in AX]
    Rr, rk = nmod_mat(rows, P).rref()
    piv = [next(j for j in range(32) if int(Rr[i, j])) for i in range(rk)]
    basis = []
    for f in [j for j in range(32) if j not in piv]:
        v = np.zeros(32, dtype=np.int64); v[f] = 1
        for i, pj in enumerate(piv):
            v[pj] = (-int(Rr[i, f])) % P
        basis.append(v)
    return basis


if __name__ == '__main__':
    p, kl = fx.momenta(fx.vector({2: 3, 7: 5}))
    S = np.array(fx.SIG)
    lb = unit(31) + unit(24)
    out = []
    for t in (3, 7, 12345):
        lam = (unit(0) + t * unit(7)) % P
        b0_low, b0_up = [], []
        for kk in kl:
            pt = XPoint(lam, lb, [unit(0)], (S * np.array(kk)) % P)
            b0_low.append(b0_vec(pt, pt.Ml % P)); b0_up.append(b0_vec(pt, pt.Mu % P))
        basis = rbasis(lb)
        Mu = bil(lb, lb, 2)
        V1num, _, _ = R_tensors(Mu, [bil(lb, s, 2) for s in basis], lam)
        r1 = [V1num(bil(lb, s, 2))[a] % P for s in basis for a in AX]
        pt = XPoint(lam, lb, basis[:3], (S * np.array(kl[0])) % P)
        dd = []
        for si in range(3):
            A1, _ = CK.b1_ops(pt, c_term(pt, CK.b1_piece, 1, [si]))
            dd += [A1[X] % P for X in range(32)] + [A1[:, X] % P for X in range(32)]
        # U columns span = T_lambda ?
        Gl = [G[a].dot(lb) % P for a in AX]
        xs = []
        for i in range(32):
            e = unit(i)
            cand = Gl + xs + [e]
            if nmod_mat([list(map(int, v)) for v in cand], P).rank() == 9 + len(xs) + 1:
                xs.append(e)
        l0, l1 = ZM.line_lambda()
        Ucols = [(u[0] + t * u[1]) % P for u in (ZM.u_map(lb, [l0, l1], x) for x in xs)]
        rU = nmod_mat([list(map(int, v)) for v in Ucols], P).rank()
        rUT = nmod_mat([list(map(int, v)) for v in Ucols + Tspan(lam)], P).rank()
        rec = dict(t=t, U_rank=rU, U_plus_T_rank=rUT,
                   b0_verified_each=[nrank(lam, [v])[0] for v in b0_low], b0_verified_all=nrank(lam, b0_low)[0],
                   b0_upperM_each=[nrank(lam, [v])[0] for v in b0_up], b0_upperM_all=nrank(lam, b0_up)[0],
                   R1_family=nrank(lam, r1)[0], b1a_DD_directions=nrank(lam, dd)[0])
        print(rec, flush=True)
        out.append(rec)
    json.dump(dict(prime=P, line='lambda = e0 + t e7, lbar = e31 + e24', results=out), open('C0008-capacity%s.json' % ('' if P == 1048573 else '-p2'), 'w'), indent=1)
