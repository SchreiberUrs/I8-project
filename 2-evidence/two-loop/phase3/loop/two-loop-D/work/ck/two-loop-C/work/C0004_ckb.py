"""C4.1e (track C): the complete Cederwall-Karlsson b-ghost of 1212.5175 eq. (2.30), b = b0 + b1 + b2 + b3, tested
order by order in r against {Q, b} = box (Q = q + s), in the operator calculus of C0004_bghost.py.

CK's b2 and b3 differ in form from Karlsson's 1412.5983 (4.4a): b2 contains (omega g D) bilinears of ranks 3, 2, 5 and
b3 contains (omega g omega) bilinears of ranks 5 and 2 (omega to the right of all coefficients).
  b1 = -1/12 eta^-2 L1 [X1 + 2/7 X2][(D g_ijk D) - 24 N_[ij d_k]]        (verified in C0004_ckb1.py; in our units the
       N-part enters with half the printed weight, the same factor 2 as for Karlsson's b1)
  b2 = 1/2 eta^-3 L2_{ab,cd,ef} [ T1 + 2/7 T2 + 9/7 T3 + 1/3 T4 - 3 T5 ]
       T1 = (l g^ab l)(l g^cde_ij l)(w g^fij D)          T2 = eta^df (l g^ab l)(l g^ce_ijk l)(w g^ijk D)
       T3 = eta^df (l g^ab l)(l g^c_i l)(w g^ei D)        T4 = (l g^ce l)(l g^fa_ijk l)(w g^dbijk D)
       T5 = eta^df (l g^ce l)(l g^a_i l)(w g^bi D)
  b3 = 2/3 eta^-4 L3_{ab,cd,ef,gh} (l g^ab l)(l g^ce l) [ U1 - 9 U2 ]
       U1 = (l g^dg_ijk l)(w g^fhijk w)                   U2 = eta^df (l g^g_i l)(w g^hi w)
Each T and U carries a free scalar; b0, b1 are fixed (verified).  Identities:
  r^2: {s, b1} + {q, b2} = 0   (DD antisymmetric part, DD trace part, N-vector part)
  r^3: {s, b2} + {q, b3} = 0   (D.N matrices)
  r^4: {s, b3} = 0             (second-order symbol)
Gauge diagnostics: an omega-operator is well defined on the cone iff its omega-slots are tangent, (l g^e V) = 0.
"""
import os as _os, sys
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import itertools, json, time
import numpy as np
from C0004_bghost import *

CINV = (-C) % P


def upper_bil_matrix(idx):
    k = len(idx)
    if k % 2 == 0:
        return (-C.dot(SF.blade(idx))) % P
    return SF.LL(idx) % P


_ST = {}


def stack(k):
    """combos of rank k, stacked lower-spinor bilinear matrices M(idx) (upper vector indices), permutation gather data."""
    if k not in _ST:
        combos = list(itertools.combinations(AX, k))
        Ms = np.array([CINV.T.dot(upper_bil_matrix(c)).dot(CINV) % P for c in combos], dtype=np.int64)
        perms = list(itertools.permutations(range(k)))
        sg = np.array([SF.psign(list(p)) for p in perms], dtype=np.int64)
        gidx = np.array([[[c[p[t]] for t in range(k)] for p in perms] for c in combos], dtype=np.int64)
        _ST[k] = (combos, Ms, sg, gidx)
    return _ST[k]


def contract(K):
    """sum over ordered index tuples K_{idx} M^{idx}: lower vector indices of K against the upper ones of M."""
    k = K.ndim
    combos, Ms, sg, gidx = stack(k)
    vals = K[tuple(gidx[..., t] for t in range(k))] % P            # (ncombo, nperm)
    coef = (vals * sg[None, :]).sum(axis=1) % P
    return np.tensordot(coef, Ms, axes=(0, 0)) % P


# ---------------------------------------------------------------- coefficient tensors (lower vector indices)
def X1(pt, m):      # (l g^abcij l) eta^dk  ->  K_{ijk}
    T = ein([('ab', m[0]), ('cd', m[1]), ('abcij', pt.V5)], 'ijd')      # d lower (from L), i,j upper
    return lowered(T, (0, 1))


def X2(pt, m):      # (l g^acijk l) eta^bd
    return lowered(ein([('ab', lowered(m[0], (1,))), ('cb', m[1]), ('acijk', pt.V5)], 'ijk'), (0, 1, 2))


def b1_piece(pt, m):
    return (X1(pt, m) + 2 * inv(7) * X2(pt, m)) % P


def Ll_mixed(pt):
    return lowered(pt.Ll, (1,))          # (l g^c_i l)


def T1(pt, m):
    V = lowered(pt.V5, (3, 4))
    return ein([('ab', m[0]), ('cd', m[1]), ('ef', m[2]), ('ab', pt.Ll), ('cdeij', V)], 'fij')


def T2(pt, m):
    V = lowered(pt.V5, (2, 3, 4))
    return ein([('ab', m[0]), ('cd', m[1]), ('ed', lowered(m[2], (1,))), ('ab', pt.Ll), ('ceijk', V)], 'ijk')


def T3(pt, m):
    return ein([('ab', m[0]), ('cd', m[1]), ('ed', lowered(m[2], (1,))), ('ab', pt.Ll), ('ci', Ll_mixed(pt))], 'ei')


def T4(pt, m):
    V = lowered(pt.V5, (2, 3, 4))
    return ein([('ab', m[0]), ('cd', m[1]), ('ef', m[2]), ('ce', pt.Ll), ('faijk', V)], 'dbijk')


def T5(pt, m):
    return ein([('ab', m[0]), ('cd', m[1]), ('ed', lowered(m[2], (1,))), ('ce', pt.Ll), ('ai', Ll_mixed(pt))], 'bi')


def U1(pt, m):
    V = lowered(pt.V5, (2, 3, 4))
    return ein([('ab', m[0]), ('cd', m[1]), ('ef', m[2]), ('gh', m[3]), ('ab', pt.Ll), ('ce', pt.Ll), ('dgijk', V)], 'fhijk')


def U2(pt, m):
    return ein([('ab', m[0]), ('cd', m[1]), ('ed', lowered(m[2], (1,))), ('gh', m[3]), ('ab', pt.Ll), ('ce', pt.Ll),
                ('gi', Ll_mixed(pt))], 'hi')


TS = [('T1', T1, 1, 1), ('T2', T2, 2, 7), ('T3', T3, 9, 7), ('T4', T4, 1, 3), ('T5', T5, -3, 1)]
US = [('U1', U1, 1, 1), ('U2', U2, -9, 1)]


# ---------------------------------------------------------------- operator forms
def b1_ops(pt, K):
    """b1 = (1/12) eta^-2 L1 [X1 + 2/7 X2] [(D g D) - 12 N d] in our units: DD matrix and N-vector."""
    A = contract(K) * inv(12) % P
    v = 0
    for (a, b, c) in (('i', 'j', 'k'), ('j', 'k', 'i'), ('k', 'i', 'j')):
        v = (v + ein([('ijk', K), (a + b + 'Z', pt.w), (c, pt.kup)], 'Z')) % P
    v = (-12) * inv(3) % P * v % P * inv(12) % P
    return A, v


def dn(K):
    """(omega g D) with coefficient K -> D.N matrix R[X(D), Z(omega)]."""
    return contract(K).T % P


def tangency_defect(pt, R):
    """max over X of the number of nonzero (l C G^e R[X,:]) -> 0 iff every omega-slot is tangent."""
    lC = pt.lam.dot(C) % P
    tot = 0
    for e in AX:
        u = lC.dot(G[e]) % P
        tot += int(np.count_nonzero(R.dot(u) % P))
    return tot


def r2_r3_columns(pt, do_r3=True):
    names = ['b1'] + [t[0] for t in TS] + [u[0] for u in US]
    ke = pt.ke
    mats = {n: np.zeros((32, 32), dtype=np.int64) for n in names}
    nvs = {n: np.zeros(32, dtype=np.int64) for n in names}
    K = s_term(pt, b1_piece, 1, [0, 1])
    mats['b1'], nvs['b1'] = b1_ops(pt, K)
    diag = {}
    for n, f, _, _ in TS:
        R = dn(c_term(pt, f, 2, [0, 1]))
        mats[n] = R; nvs[n] = (-ke.dot(R)) % P
        diag[n + '_tan'] = tangency_defect(pt, R)
    rows = []
    for (a, b) in zip(*np.triu_indices(32, 1)):
        rows.append([int((mats[n][a, b] - mats[n][b, a]) % P) for n in names])
    rows.append([int(np.sum(((mats[n] + mats[n].T) % P) * pt.CGk) % P) for n in names])
    for x in range(32):
        rows.append([int(nvs[n][x]) for n in names])
    rows3 = []
    if do_r3:
        DN = {n: np.zeros((32, 32), dtype=np.int64) for n in names}
        for n, f, _, _ in TS:
            DN[n] = dn(s_term(pt, f, 2, [0, 1, 2]))
        for n, f, _, _ in US:
            S = contract(c_term(pt, f, 3, [0, 1, 2]))
            DN[n] = (S + S.T) % P
            diag[n + '_tan'] = tangency_defect(pt, (S + S.T) % P)
        for a in range(32):
            for b in range(32):
                rows3.append([int(DN[n][a, b]) for n in names])
    return names, rows, rows3, diag


def nullspace(names, rows, fix='b1'):
    A = nmod_mat(rows, P)
    R, rk = A.rref()
    piv = [next(j for j in range(len(names)) if int(R[i, j])) for i in range(rk)]
    free = [j for j in range(len(names)) if j not in piv]
    sols = []
    for f in free:
        v = [0] * len(names); v[f] = 1
        for i, pj in enumerate(piv):
            v[pj] = (-int(R[i, f])) % P
        jf = names.index(fix)
        sc = inv(v[jf]) if v[jf] else 1
        sols.append({names[j]: rat(v[j] * sc) for j in range(len(names)) if v[j]})
    return rk, sols


if __name__ == '__main__' and sys.argv[1:2] == ['r4']:
    # second stage: python C0004_ckb.py r4  -> adds the solved checks (tangency, r^4) to the JSON of the first stage
    fn = 'C0004-ckb.json' if P == 1048573 else 'C0004-ckb-p2.json'
    d = json.load(open(fn))
    sol = d['r2_r3']['null_space'][0]
    d['solved_checks'] = {s: solved_checks(s, sol) for s in (1, 2)}
    print(json.dumps(d['solved_checks'], indent=1))
    json.dump(d, open(fn, 'w'), indent=1)
elif __name__ == '__main__':
    t0 = time.time()
    seeds = [int(a) for a in sys.argv[1:]] or [1, 2]
    allr2, allr3, diags = [], [], {}
    for seed in seeds:
        pt = Point(seed)
        if not pt.ok:
            continue
        names, r2, r3, dg = r2_r3_columns(pt)
        allr2 += [r for r in r2 if any(r)]; allr3 += [r for r in r3 if any(r)]
        diags[seed] = dg
        print('seed', seed, round(time.time() - t0, 1), dg, flush=True)
    printed = {n: '%d/%d' % (a, b) if b != 1 else str(a) for n, _, a, b in TS + US}
    rk2, s2 = nullspace(names, allr2)
    rk23, s23 = nullspace(names, allr2 + allr3)
    out = dict(prime=P, seeds=seeds, columns=names, printed_relative_weights=printed,
               r2=dict(rank=rk2, null_space=s2), r2_r3=dict(rank=rk23, null_space=s23),
               tangency_defects=diags, seconds=round(time.time() - t0, 1))
    print(json.dumps(out, indent=1))
    json.dump(out, open('C0004-ckb.json' if P == 1048573 else 'C0004-ckb-p2.json', 'w'), indent=1)


def solved_checks(seed, sol):
    """At the solved coefficients: tangency of the full b2 and b3, and the r^4 identity {s, b3} = 0."""
    pt = Point(seed, nslots=4)
    fr = lambda x: (int(x.split('/')[0]) * inv(int(x.split('/')[1])) if '/' in x else int(x)) % P
    cT = {n: fr(sol[n]) for n, _, _, _ in TS}; cU = {n: fr(sol[n]) for n, _, _, _ in US}
    R = sum(cT[n] * dn(c_term(pt, f, 2, [0, 1])) for n, f, _, _ in TS) % P   # pieces have different ranks
    out = dict(b2_tangency_defect=tangency_defect(pt, R), b2_nonzero=int(np.count_nonzero(R)))
    S = {}
    for n, f, _, _ in US:
        S[n] = contract(c_term(pt, f, 3, [0, 1, 2]))
    Sb3 = sum(cU[n] * S[n] for n in S) % P
    Sy = (Sb3 + Sb3.T) % P
    out.update(b3_tangency_defect=tangency_defect(pt, Sy), b3_nonzero=int(np.count_nonzero(Sy)))
    t0 = time.time()
    S4 = {}
    for n, f, _, _ in US:
        K4 = s_term(pt, f, 3, [0, 1, 2, 3])
        X = contract(K4); S4[n] = (X + X.T) % P
    tot = sum(cU[n] * S4[n] for n in S4) % P
    out.update(r4_U1_nonzero=int(np.count_nonzero(S4['U1'])), r4_U2_nonzero=int(np.count_nonzero(S4['U2'])),
               r4_combination_nonzero=int(np.count_nonzero(tot)), r4_seconds=round(time.time() - t0, 1))
    # does any ratio of U1,U2 kill r^4?  rank of the two columns
    rows = [[int(S4['U1'][a, b]), int(S4['U2'][a, b])] for a in range(32) for b in range(32) if S4['U1'][a, b] or S4['U2'][a, b]]
    out['r4_rank_of_U_columns'] = nmod_mat(rows, P).rank() if rows else 0
    return out
