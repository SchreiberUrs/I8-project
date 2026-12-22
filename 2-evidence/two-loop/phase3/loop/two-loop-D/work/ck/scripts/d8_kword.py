"""Track D, INSTR-D-0008 (D8.3): one-loop K-word, S-side orders, minimal family.
Chain (C0008_localized): b(k0) V4 b(k4) V3 b(k3) V2 b(k2) V1 b(k1) V0; the K-word puts K = b b'/box_e^2 on the line at
b-position EPOS (default 0, momentum k0); box_e^-2 is a number and is dropped.  b = CK (C0004_ckb, b = b0 - b1 as in
C0008: A1 = -b1_ops A); b' = Berkovits-Guillen's simplified b = Karlsson's b at r^0, r^1 (REPORT-C-0006 C6.1), whose
DD part in the same convention is A1' = +c_term(b1a) (sign fixed by {q, b1} = -{s, b0}: d8_wcompare.qcompare).
b0' = b0, so b0 b0' = 1/2 V g V = 0 (C0005-bb b0_squared_zero) and the K-line starts at r^1.  In the saturated
(derivative-free) sector only the top D^3 part survives:  b0 b'1a + b1a b0  ->  items [D(V_e), B1a(A1')] + [B1a(A1), D(V_e)].
Minimal family m = 3 (Q^20 channel): K-line D^3 (1 r, 3 rows) + 4 b0 + 2 loop-side R1 + 3 loop-side R0, external R0
everywhere: D rows 3 + 4 + 2 = 9, + 23 U = 32.  Fable's generic-b' count at m = 3 is 20 patterns; here 2 x C(5,2) = 20 terms
(the K-line is the sum of its two orderings).  Sign rules, pair contraction, U columns, eps-saturated r-assignment and
normalisation F(s)/det B as in C0008_localized.S / C0011_contour / C0012_sorders (engine unchanged, imported).
Controls: BPRIME=same (b' = b: the D^3 part must cancel identically, b^2 = 0 at D^3); BPRIME=mut (A1' -> 2 A1').
Outputs: (a) t-orders at fixed s of S, det B and S F/det B on lambda(t) = e0 + t e7, lbar(s) = e31 + s e24;
(b) with PIN=1 (one eps pinned to the conjugate normal direction, C0012), the s-order at s -> 0 of S F/det B at t0 = 5, 7.
python3 -B d8_kword.py t  [s ...]   |   PIN=1 python3 -B d8_kword.py s"""
import os as _os, sys, json, time, itertools
sys.path.insert(0, _os.getcwd())
import numpy as np
from flint import nmod_mat
import C0008_localized as L
from C0008_localized import mmod, unit, inv, interp_check
from C0004_bghost import P, G, C, AX, bil, lowered, c_term, rat
import C0004_ckb as CK
from C0005_bcheck import XPoint, b0_vec
from C0005_sfcalc import R_tensors
from C0005_bb import b1a as K_b1a
from C0012_sorders import contourize, detB
from C0011_contour import ratfit

EPOS = int(_os.environ.get('EPOS', '0'))
BPRIME = _os.environ.get('BPRIME', 'K')
M = 3


def pair_det(Cm, Amat):
    """C0008's pair contraction: det[cols(30), pair] for the antisymmetric DD matrix Amat."""
    Nt = nmod_mat([[int(x) for x in Cm[:, j]] for j in range(Cm.shape[1])], P)
    Rr, rk = Nt.rref()
    pv = [next(j for j in range(32) if int(Rr[i, j])) for i in range(rk)]
    free = [j for j in range(32) if j not in pv]
    ns = []
    for f in free:
        v = np.zeros(32, dtype=np.int64); v[f] = 1
        for i2_, pj in enumerate(pv):
            v[pj] = (-int(Rr[i2_, f])) % P
        ns.append(v)
    if len(ns) != 2:
        return 0
    n1, n2 = ns
    z1, z2 = unit(free[0]), unit(free[1])
    Mz = np.concatenate([Cm, z1.reshape(32, 1), z2.reshape(32, 1)], axis=1)
    dz = int(nmod_mat([[int(x) for x in row] for row in Mz], P).det())
    den = (int(n1 @ z1) * int(n2 @ z2) - int(n1 @ z2) * int(n2 @ z1)) % P
    kap = dz * inv(den) % P
    val = (int(n1.astype(object) @ Amat.astype(object) @ n2.astype(object)) -
           int(n2.astype(object) @ Amat.astype(object) @ n1.astype(object))) % P
    return kap * val % P


def S_kword(st, t, bprime=BPRIME, epos=EPOS):
    lam = st.lam(t); lb = st.lb; A = st.A
    slots = [st.rbasis[a] for a in A]
    pts = {}

    def pt_k(klow):
        key = tuple(int(x) for x in klow)
        if key not in pts:
            pts[key] = XPoint(lam, lb, slots, klow)
        return pts[key]
    pt0 = pt_k(st.k_low[0]); ie = pt0.ie; Mu = pt0.Mu
    Llow = lowered(bil(lam, lam, 2), (0, 1))
    V1num, _, _ = R_tensors(Mu, [bil(lb, s_, 2) for s_ in slots], lam)
    V1 = {a: V1num(bil(lb, st.rbasis[a], 2)) * ie % P * ie % P for a in A}
    A1, A1p = {}, {}
    for si, a in enumerate(A):
        Am, _ = CK.b1_ops(pt0, c_term(pt0, CK.b1_piece, 1, [si]))
        A1[a] = (-Am) % P
        Ak = c_term(pt0, K_b1a, 1, [si]) % P
        A1p[a] = {'K': Ak, 'same': A1[a], 'mut': 2 * Ak % P}[bprime]
    b0v = [b0_vec(pt_k(kl), pt_k(kl).ie * pt_k(kl).Ml % P) for kl in st.k_low]
    Cj = []
    for j in range(5):
        R0e = ie * (Mu.astype(object).dot(st.p_low[j].astype(object)) % P) % P
        Cj.append(np.array([int(sum(int(Llow[a, b]) * int(R0e[a]) for a in AX) % P) for b in AX], dtype=np.int64))
    loopR0 = [int(ie * int(sum(int(Cj[j][b]) * int((Mu.astype(object).dot(st.k_low[j].astype(object)) % P)[b])
                               for b in AX) % P) % P) for j in range(5)]
    w = {(j, a): ((-1) * sum(int(Cj[j][b]) * V1[a][b] for b in AX)) % P for j in range(5) for a in A}
    Ucols = [(u[0] + t * u[1]) % P for u in st.Upar]
    prop_order = [0, 4, 3, 2, 1]; vert_order = [4, 3, 2, 1, 0]
    total, nterms = 0, 0
    for order in ('alpha', 'beta'):
        for r1s in itertools.combinations(range(5), 2):
            items, coef = [], 1
            for pos in range(5):
                prop = prop_order[pos]
                if pos == epos:
                    if order == 'alpha':                 # b0 b'1a
                        items += [('D', b0v[prop]), ('B1a', 'bp')]
                    else:                                # b1a b0
                        items += [('B1a', 'b'), ('D', b0v[prop])]
                else:
                    items.append(('D', b0v[prop]))
                vj = vert_order[pos]
                items.append(('F', 0 if vj == st.lamv else 1))
                if vj in r1s:
                    items.append(('R1', vj))
                else:
                    coef = coef * loopR0[vj] % P
            assert sum(1 for it in items if it[0] in ('R1', 'B1a')) == M
            for sigma in itertools.permutations(A, M):
                sign, odd, cols, dpos, pair, ri = 1, 0, [], [], None, 0
                for i, it in enumerate(items):
                    if it[0] == 'F':
                        odd += it[1]
                    elif it[0] == 'D':
                        cols.append(it[1]); dpos.append(i); odd += 1
                    elif it[0] == 'R1':
                        a = sigma[ri]; ri += 1
                        if odd % 2:
                            sign = -sign
                        cols.append(w[(it[1], a)]); dpos.append(i); odd += 1
                    else:
                        a = sigma[ri]; ri += 1
                        if odd % 2:
                            sign = -sign
                        pair = (a, it[1]); dpos += [i, i]
                if (len(st.B) * (odd % 2)) % 2:
                    sign = -sign
                perm = list(sigma) + list(st.B)
                if sum(1 for x in range(23) for y in range(x + 1, 23) if perm[x] > perm[y]) % 2:
                    sign = -sign
                fpos = [i for i, it in enumerate(items) if it[0] == 'F' and it[1] == 1]
                if sum(sum(1 for f in fpos if f > dp) for dp in dpos) % 2:
                    sign = -sign
                Cm = np.stack(cols + Ucols, axis=1)
                a, which = pair
                det = pair_det(Cm, A1[a] if which == 'b' else A1p[a])
                total = (total + sign * coef % P * det) % P
                nterms += 1
    return total, nterms


def make(s):
    st = L.Setup()
    F = contourize(st, s, M)
    st.A = list(range(M)); st.B = list(range(M, 23))
    return st, F


def t_orders(s, NS=int(_os.environ.get('NS', '44')), SH=int(_os.environ.get('SH', '30'))):
    st, F = make(s)
    ts = list(range(2, 2 + NS + 4))
    Sv, Bv = {}, {}
    for t in ts:
        Sv[t], nt = S_kword(st, t)
        Bv[t] = detB(st, t)
    if all(v == 0 for v in Sv.values()):
        return dict(s=s, S_identically_zero_on_samples=True, nterms=nt)
    Sc, Sok = interp_check(Sv, ts[:NS], ts[NS:], SH)
    Bc, Bok = interp_check(Bv, ts[:30], ts[30:34], 0)
    So = next(e for e, x in enumerate(Sc) if x) - SH
    Bo = next(e for e, x in enumerate(Bc) if x)
    return dict(s=s, nterms=nt, verified=dict(S=Sok, B=Bok), S_order=So, S_degree_shifted=len(Sc) - 1, detB_order=Bo,
                normalized_order=So - Bo, F=int(F))


def s_orders(t0, NSV=int(_os.environ.get('NSV', '22'))):
    ss = list(range(1, NSV + 1))
    vals = []
    for s in ss:
        st, F = make(s)
        v, _ = S_kword(st, t0)
        vals.append(v * F % P * inv(detB(st, t0)) % P)
    return ratfit(ss, vals)


if __name__ == '__main__':
    mode = sys.argv[1] if len(sys.argv) > 1 else 't'
    t0_ = time.time()
    out = dict(prime=P, epos=EPOS, bprime=BPRIME, m=M, pin=_os.environ.get('PIN', '0'), mode=mode)
    if mode == 't':
        for s in [int(x) for x in sys.argv[2:]] or [1, 2]:
            r = t_orders(s)
            out['s%d' % s] = r
            print(json.dumps(r), round(time.time() - t0_, 1), flush=True)
    else:
        for t0 in (5, 7):
            f = s_orders(t0)
            out['t%d' % t0] = f
            print('t0', t0, f, round(time.time() - t0_, 1), flush=True)
    out['seconds'] = round(time.time() - t0_, 1)
    json.dump(out, open(_os.environ.get('OUT', 'd8_kword-%s-%s-e%d-pin%s.json' % (mode, BPRIME, EPOS, out['pin'])), 'w'), indent=1, default=str)


def offshell(st, pe, seed=int(_os.environ.get('DSEED', '2468'))):
    """Shift every line momentum by a null delta with delta.k_j = 0 for the four lines j != pe (C's kinematics put all five
    lines on shell): the four cut lines stay null, the external momenta are unchanged, and line pe gets
    k_pe^2 = 2 k_pe.delta != 0 (the K-line must be off shell; box_e^-2 is then a finite number)."""
    rng = np.random.default_rng(seed)
    others = [st.k_low[j] for j in range(5) if j != pe]
    rows = [[int(x) for x in (np.array(k, dtype=object).dot(L.ETA.astype(object)) % P)] for k in others]
    from C0011_contour import nullspace
    ns = nullspace(rows, 11)
    while True:
        a = sum(int(rng.integers(0, P)) * v.astype(object) for v in ns) % P
        b = sum(int(rng.integers(0, P)) * v.astype(object) for v in ns) % P
        qa, qb, qab = L.dot(a, a), L.dot(b, b), L.dot(a, b)
        # q(a + tau b) = qa + 2 tau qab + tau^2 qb = 0
        if qb == 0:
            continue
        disc = (qab * qab - qa * qb) % P
        r = L.sqrt_mod(disc)
        if r is None:
            continue
        tau = (-qab + r) * inv(qb) % P
        d = np.array([int(x) for x in (a + tau * b) % P], dtype=np.int64)
        if L.dot(d, d) == 0 and all(L.dot(d, k) == 0 for k in others) and L.dot(d, st.k_low[pe]) != 0:
            break
    st.k_low = [(k + d) % P for k in st.k_low]
    st.offshell_delta = d
    return L.dot(st.k_low[pe], st.k_low[pe])


_make_onshell = make


def make(s):
    st, F = _make_onshell(s)
    if _os.environ.get('OFFSHELL', '1') == '1':
        st.ke2 = offshell(st, [0, 4, 3, 2, 1][EPOS])
    return st, F
