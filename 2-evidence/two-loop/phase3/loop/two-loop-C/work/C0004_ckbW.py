"""C4.1f (track C): CK's b (1212.5175 eq. 2.30) with the gauge-invariant derivative W = P^t omega of their App. C
(P = projector onto the tangent space T_lambda of the cone along K = span{g_a lbar}), checked at r^2 and r^3.
b2 as printed has non-tangent omega-slots (normal component of rank 9, C0004_ckb.py); b3 is tangent, so b3_W = b3.
r^2: {s, b1} + {q, b2_W} = 0;  r^3: {s, b2_W} + {q, b3} = 0, where s also acts on P(lbar):
  dP(s) = -P B' D_K B^-1,  B = [T-basis | g_a lbar],  B' = [0 | g_a s].
"""
import os as _os, sys
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import json, time
import numpy as np
import C0004_ckb as M
from C0004_bghost import *


def basis_idx(vecs):
    out, idx = [], []
    for i, v in enumerate(vecs):
        cand = out + [v]
        if nmod_mat([list(map(int, x)) for x in cand], P).rank() == len(cand):
            out.append(v); idx.append(i)
    return out, idx


def proj_data(pt):
    T, _ = basis_idx([pt.lam % P] + [pt.w[i, j] for i in AX for j in AX if i < j])
    Kc, kidx = basis_idx([G[a].dot(pt.lb) % P for a in AX])
    B = np.array(T + Kc, dtype=np.int64).T % P
    Bi = nmod_mat(B.tolist(), P).inv()
    Bi = np.array([[int(Bi[i, j]) for j in range(32)] for i in range(32)], dtype=np.int64)
    DT = np.diag([1] * len(T) + [0] * len(Kc)).astype(np.int64)
    Pr = B.dot(DT).dot(Bi) % P

    def dP(s):
        Bp = np.zeros((32, 32), dtype=np.int64)
        for c, a in enumerate(kidx):
            Bp[:, len(T) + c] = G[a].dot(s) % P
        return (-(Pr.dot(Bp) % P).dot(Bi)) % P       # B' already zero on the T block
    return len(T), len(Kc), Pr, dP


def fr(x):
    return (int(x.split('/')[0]) * inv(int(x.split('/')[1])) if '/' in x else int(x)) % P


def run(seed, sol):
    pt = Point(seed, nslots=3)
    nT, nK, Pr, dP = proj_data(pt)
    out = dict(dimT=nT, dimK=nK, projector=bool(not np.any((Pr.dot(Pr) - Pr) % P)))
    dPs = [dP(s) for s in pt.sl]
    # Leibniz check of dP: P dP + dP P = dP
    out['dP_leibniz'] = all(not np.any((Pr.dot(d) + d.dot(Pr) - d) % P) for d in dPs)
    cT = {n: fr(sol[n]) for n, _, _, _ in M.TS}
    # the five pieces have different tensor ranks: contract each to a D.N matrix before combining
    comb = lambda fn: sum(cT[n] * fn(f) for n, f, _, _ in M.TS) % P
    # r^3, s-part of b2_W
    Rs = comb(lambda f: M.dn(s_term(pt, f, 2, [0, 1, 2])))
    e3 = pow(pt.ie, 3, P)
    g = {}
    for a in range(3):
        for b in range(3):
            if a != b:
                g[(a, b)] = comb(lambda f: M.dn(Lsum(pt, f, [pt.Ml, pt.Pl[a], pt.Pl[b]]) * e3 % P))
    R2c = comb(lambda f: M.dn(c_term(pt, f, 2, [0, 1])))
    out['b2_tangency_defect'] = M.tangency_defect(pt, R2c)
    lC = pt.lam.dot(C) % P
    # gauge invariance alone: normal components of the five pieces as columns
    Rn = {n: M.dn(c_term(pt, f, 2, [0, 1])) for n, f, _, _ in M.TS}
    trows = []
    for e in AX:
        u = lC.dot(G[e]) % P
        cols = [Rn[n].dot(u) % P for n, _, _, _ in M.TS]
        trows += [[int(c[x]) for c in cols] for x in range(32)]
    rk, sols = M.nullspace([t[0] for t in M.TS], [r for r in trows if any(r)], fix='T1')
    out['b2_gauge_invariance_alone'] = dict(rank=rk, null_space=sols)
    out['b2_normal_rank'] = nmod_mat([[int(x) for x in R2c.dot(lC.dot(G[e]) % P) % P] for e in AX], P).rank()
    import itertools
    Rp = 0
    for perm in itertools.permutations(range(3)):
        Rp = (Rp + SF.psign(list(perm)) * g[(perm[1], perm[2])].dot(dPs[perm[0]].T)) % P
    DN_b2W = (Rs.dot(Pr.T) + Rp) % P
    DN_b2 = Rs
    S = {n: M.contract(c_term(pt, f, 3, [0, 1, 2])) for n, f, _, _ in M.US}
    cols_W = [DN_b2W] + [(S[n] + S[n].T) % P for n in S]
    cols_0 = [DN_b2] + [(S[n] + S[n].T) % P for n in S]
    names = ['b2', 'U1', 'U2']
    for tag, cols in (('ambient_omega', cols_0), ('W', cols_W)):
        rows = [[int(c[a, b]) for c in cols] for a in range(32) for b in range(32)]
        rows = [r for r in rows if any(r)]
        rk, sols = M.nullspace(names, rows, fix='b2')
        out['r3_' + tag] = dict(rank=rk, null_space=sols)
    # r^2 with W
    ke = pt.ke
    names2 = ['b1'] + [t[0] for t in M.TS]
    mats, nvs = {}, {}
    K = s_term(pt, M.b1_piece, 1, [0, 1]); mats['b1'], nvs['b1'] = M.b1_ops(pt, K)
    for n, f, _, _ in M.TS:
        R = M.dn(c_term(pt, f, 2, [0, 1])).dot(Pr.T) % P
        mats[n] = R; nvs[n] = (-ke.dot(R)) % P
    rows = [[int((mats[n][a, b] - mats[n][b, a]) % P) for n in names2] for (a, b) in zip(*np.triu_indices(32, 1))]
    rows.append([int(np.sum(((mats[n] + mats[n].T) % P) * pt.CGk) % P) for n in names2])
    rows += [[int(nvs[n][x]) for n in names2] for x in range(32)]
    rk, sols = M.nullspace(names2, [r for r in rows if any(r)])
    out['r2_W'] = dict(rank=rk, null_space=sols)
    return out


if __name__ == '__main__':
    t0 = time.time()
    fn = 'C0004-ckb.json' if P == 1048573 else 'C0004-ckb-p2.json'
    sol = json.load(open(fn))['r2_r3']['null_space'][0]
    res = {s: run(s, sol) for s in (1, 2)}
    res['solution_used'] = sol; res['prime'] = P; res['seconds'] = round(time.time() - t0, 1)
    print(json.dumps(res, indent=1))
    json.dump(res, open('C0004-ckbW.json' if P == 1048573 else 'C0004-ckbW-p2.json', 'w'), indent=1)
