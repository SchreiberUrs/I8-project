"""Track D, INSTR-D-0008 (D8.3): one-loop K-word, omega-free family m = 5 (Q^18 channel), S-side orders.
K-line (b-position EPOS) = b b' at r^1, normal-ordered into pi-rows (chain-order D-monomials, contraction 1/2 g for each
ordered pair):  r [ V^(A - A') DDD  +  Y.D  +  (V.D)((u - u').d_lambda)(downstream; omega-type, excluded) ],
  Y = (A_a + A'_a) g V + (u.d_lambda) V      (A, u: CK's b1 in the b = b0 + r(A DD + u.d) convention, A_a antisymmetric
                                               part; A' = BG/Karlsson; for b' = b, Y = W of C0005_bb, i.e. (b^2)_1 = r W.D).
The D^3 part drops out of every saturated sector (d8_kword_zero.py: A - A' vanishes on Ann(U)), so the omega-free
K-line contributes one row: the column Y_a (r-slot a).  Family m = 5: Y + 4 b0 + {4 loop R1 + 1 R0 | 1 b1a + 3 R1 + 2 R0},
external R0 everywhere: rows 1 + 4 + 4 = 9 (+ 23 U).  45 patterns x 5! slot assignments.
BPRIME=K (BG), same (b' = b, i.e. K = b^2/box^2 = b b^dagger/box^2 at r <= 1, since b^dagger = b at r^1), mut (A' -> 2A').
Conventions (C0008): A1 = -b1_ops A, u1 = -b1_ops u (CK);  A1' = +c_term(b1a), u1' = +1/2 sum c_term(b1b, b1c1, b1c2) (BG),
checked: {q, b1} D-vectors agree (d8_wcompare.qcompare).
python3 -B d8_kword5.py t [s ...]  |  PIN=1 python3 -B d8_kword5.py s"""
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
from C0005_bb import b1a as K_b1a, deriv_interp, b0_vec_at
from C0012_sorders import contourize, detB
from C0011_contour import ratfit
from d8_kword import pair_det

EPOS = int(_os.environ.get('EPOS', '0'))
BPRIME = _os.environ.get('BPRIME', 'K')
M = 5


def Ycol(pt, kl_pt, si, bprime):
    """K-line column Y_a at r-slot si (pt carries the slots; kl_pt the line momentum)."""
    N, eta = b0_vec_at(kl_pt.lam, kl_pt.Ml, kl_pt.k)
    V = N * inv(eta) % P
    gV = (-kl_pt.CGk).dot(V) % P
    Am, um = CK.b1_ops(pt, c_term(pt, CK.b1_piece, 1, [si]))
    A1, u1 = (-Am) % P, (-um) % P
    if bprime == 'same':
        A1p = A1
    else:
        A1p = c_term(pt, K_b1a, 1, [si]) % P
        if bprime == 'mut':
            A1p = 2 * A1p % P
    anti = lambda X: (X - X.T) * inv(2) % P
    dV = deriv_interp(kl_pt.lam, u1, kl_pt.Ml, kl_pt.k)       # (u1.d_lambda) V
    return ((anti(A1) + anti(A1p)).dot(gV) + dV) % P


def S_m5(st, t, bprime=BPRIME, epos=EPOS):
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
    A1 = {}
    for si, a in enumerate(A):
        Am, _ = CK.b1_ops(pt0, c_term(pt0, CK.b1_piece, 1, [si]))
        A1[a] = (-Am) % P
    prop_order = [0, 4, 3, 2, 1]; vert_order = [4, 3, 2, 1, 0]
    pe = prop_order[epos]
    ptE = pt_k(st.k_low[pe])
    Y = {a: Ycol(ptE, ptE, si, bprime) for si, a in enumerate(A)}
    b0v = [b0_vec(pt_k(kl), pt_k(kl).ie * pt_k(kl).Ml % P) for kl in st.k_low]
    Cj = []
    for j in range(5):
        R0e = ie * (Mu.astype(object).dot(st.p_low[j].astype(object)) % P) % P
        Cj.append(np.array([int(sum(int(Llow[a, b]) * int(R0e[a]) for a in AX) % P) for b in AX], dtype=np.int64))
    loopR0 = [int(ie * int(sum(int(Cj[j][b]) * int((Mu.astype(object).dot(st.k_low[j].astype(object)) % P)[b])
                               for b in AX) % P) % P) for j in range(5)]
    w = {(j, a): ((-1) * sum(int(Cj[j][b]) * V1[a][b] for b in AX)) % P for j in range(5) for a in A}
    Ucols = [(u[0] + t * u[1]) % P for u in st.Upar]
    patterns = [dict(b1a=None, R1=r1s) for r1s in itertools.combinations(range(5), 4)]
    patterns += [dict(b1a=pos, R1=r1s) for pos in range(5) if pos != epos for r1s in itertools.combinations(range(5), 3)]
    total, nterms = 0, 0
    for pat in patterns:
        items, coef = [], 1
        for pos in range(5):
            prop = prop_order[pos]
            if pos == epos:
                items.append(('Y',))
            elif pat['b1a'] == pos:
                items.append(('B1a',))
            else:
                items.append(('D', b0v[prop]))
            vj = vert_order[pos]
            items.append(('F', 0 if vj == st.lamv else 1))
            if vj in pat['R1']:
                items.append(('R1', vj))
            else:
                coef = coef * loopR0[vj] % P
        assert sum(1 for it in items if it[0] in ('R1', 'B1a', 'Y')) == M
        for sigma in itertools.permutations(A, M):
            sign, odd, cols, dpos, pair, ri = 1, 0, [], [], None, 0
            for i, it in enumerate(items):
                k = it[0]
                if k == 'F':
                    odd += it[1]
                elif k == 'D':
                    cols.append(it[1]); dpos.append(i); odd += 1
                elif k in ('R1', 'Y'):
                    a = sigma[ri]; ri += 1
                    if odd % 2:
                        sign = -sign
                    cols.append(w[(it[1], a)] if k == 'R1' else Y[a]); dpos.append(i); odd += 1
                else:
                    a = sigma[ri]; ri += 1
                    if odd % 2:
                        sign = -sign
                    pair = a; dpos += [i, i]
            if (len(st.B) * (odd % 2)) % 2:
                sign = -sign
            perm = list(sigma) + list(st.B)
            if sum(1 for x in range(23) for y in range(x + 1, 23) if perm[x] > perm[y]) % 2:
                sign = -sign
            fpos = [i for i, it in enumerate(items) if it[0] == 'F' and it[1] == 1]
            if sum(sum(1 for f in fpos if f > dp) for dp in dpos) % 2:
                sign = -sign
            Cm = np.stack(cols + Ucols, axis=1)
            if pair is None:
                det = int(nmod_mat([[int(x) for x in row] for row in Cm], P).det())
            else:
                det = pair_det(Cm, A1[pair])
            total = (total + sign * coef % P * det) % P
            nterms += 1
    return total, nterms


def make(s):
    st = L.Setup()
    F = contourize(st, s, M)
    st.A = list(range(M)); st.B = list(range(M, 23))
    if _os.environ.get('OFFSHELL', '1') == '1':          # K-line off shell (d8_kword.offshell); OFFSHELL=0: C's all-null cut
        from d8_kword import offshell
        st.ke2 = offshell(st, [0, 4, 3, 2, 1][EPOS])
    return st, F


def t_orders(s, NS=int(_os.environ.get('NS', '44')), SH=int(_os.environ.get('SH', '30'))):
    st, F = make(s)
    ts = list(range(2, 2 + NS + 4))
    Sv, Bv = {}, {}
    for t in ts:
        Sv[t], nt = S_m5(st, t)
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
        v, _ = S_m5(st, t0)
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
    json.dump(out, open(_os.environ.get('OUT', 'd8_kword5-%s-%s-e%d-pin%s.json' % (mode, BPRIME, EPOS, out['pin'])), 'w'), indent=1, default=str)
