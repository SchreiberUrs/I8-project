"""Track D, INSTR-D-0008 (D8.3): one-loop K-word, omega-free family m = 7 = (m=5 loop family) + TWO external R1's (n_act = 2),
S-side with fixed generic functionals u_j in place of the theta-integral (as C0012_e2orders / C0012_sorders 'E2', vertex
pair EPAIR, default (1,3)).  With n_Theta = 0 this channel is parity-odd (L9); the (7,1) word of Fable's table adds one
regulator theta-row, which does not change the S-side columns: this script measures the S-side of that word's loop part.
Derived from d8_kword6.py (m = 6, one external R1):
Items as in d8_kword5.py (K-line column Y at b-position EPOS, 4 b0, {4 loop R1 + 1 R0 | 1 b1a + 3 R1 + 2 R0}) plus the
external R1 at vertex EJX (C0009_e1: item X = r-slot + D on the field; the vertex's R0/R1 coefficient vector C_j replaced by
x_s = E_s . u, field parity flipped).  45 patterns x 6! slot assignments.  |B| = 17 is odd: the C0008 chain-parity sign
for moving the B block applies.  BPRIME as in d8_kword5 (K, same, mut).
python3 -B d8_kword7.py t [s ...]  |  PIN=1 python3 -B d8_kword7.py s  |  python3 -B d8_kword7.py one"""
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
from C0012_sorders import contourize, detB
from C0011_contour import ratfit
from d8_kword import pair_det
from d8_kword5 import Ycol

EPOS = int(_os.environ.get('EPOS', '0'))
JSET = tuple(int(x) for x in _os.environ.get('EPAIR', '1,3').split(','))
BPRIME = _os.environ.get('BPRIME', 'K')
M = 7
UFIX = np.random.default_rng(4321).integers(0, P, (5, 32))          # C0012_sorders' u (rng 4321, one row per vertex)


def S_m7(st, t, bprime=BPRIME, epos=EPOS, jset=JSET):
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
    MuK = [(Mu.astype(object).dot(st.k_low[j].astype(object)) % P) for j in range(5)]
    X = {}
    for s_ in A:
        Es = np.zeros((11, 32), dtype=object)
        for b in AX:
            Es[b] = (-sum(int(Llow[a, b]) * V1[s_][a].astype(object) for a in AX)) % P
        for jx in jset:
            uj = UFIX[jx] % P
            X[(jx, s_)] = np.array([int(Es[b].dot(uj.astype(object)) % P) for b in AX], dtype=np.int64)

    def loopR0_of(cvec, j):
        return int(ie * int(sum(int(cvec[b]) * int(MuK[j][b]) for b in AX) % P) % P)

    def w_of(cvec, a):
        return ((-1) * sum(int(cvec[b]) * V1[a][b] for b in AX)) % P
    R0c = {(j, None): loopR0_of(Cj[j], j) for j in range(5)}
    R0c.update({(jx, s_): loopR0_of(X[(jx, s_)], jx) for jx in jset for s_ in A})
    Wc = {(j, None, a): w_of(Cj[j], a) for j in range(5) for a in A}
    Wc.update({(jx, s_, a): w_of(X[(jx, s_)], a) for jx in jset for s_ in A for a in A})
    Ucols = [(u[0] + t * u[1]) % P for u in st.Upar]
    patterns = [dict(b1a=None, R1=r1s) for r1s in itertools.combinations(range(5), 4)]
    patterns += [dict(b1a=pos, R1=r1s) for pos in range(5) if pos != epos for r1s in itertools.combinations(range(5), 3)]
    total, nterms = 0, 0
    for pat in patterns:
        items = []
        for pos in range(5):
            prop = prop_order[pos]
            if pos == epos:
                items.append(('Y',))
            elif pat['b1a'] == pos:
                items.append(('B1a',))
            else:
                items.append(('D', b0v[prop]))
            vj = vert_order[pos]
            par = 0 if vj == st.lamv else 1
            if vj in jset:
                items.append(('X', vj)); par ^= 1
            items.append(('F', par))
            items.append(('R1', vj) if vj in pat['R1'] else ('R0', vj))
        rpos = [i for i, it in enumerate(items) if it[0] in ('R1', 'B1a', 'Y', 'X')]
        assert len(rpos) == M
        xidx = {it[1]: rpos.index(i) for i, it in enumerate(items) if it[0] == 'X'}
        for sigma in itertools.permutations(A, M):
            xs = {j: sigma[k] for j, k in xidx.items()}
            sign, odd, cols, dpos, pair, ri, coef = 1, 0, [], [], None, 0, 1
            for i, it in enumerate(items):
                k = it[0]
                if k == 'F':
                    odd += it[1]
                elif k == 'D':
                    cols.append(it[1]); dpos.append(i); odd += 1
                elif k == 'X':
                    ri += 1
                    if odd % 2:
                        sign = -sign
                elif k == 'R0':
                    vj = it[1]
                    coef = coef * R0c[(vj, xs[vj] if vj in jset else None)] % P
                elif k in ('R1', 'Y'):
                    a = sigma[ri]; ri += 1
                    if odd % 2:
                        sign = -sign
                    if k == 'R1':
                        vj = it[1]
                        cols.append(Wc[(vj, xs[vj] if vj in jset else None, a)])
                    else:
                        cols.append(Y[a])
                    dpos.append(i); odd += 1
                else:
                    a = sigma[ri]; ri += 1
                    if odd % 2:
                        sign = -sign
                    pair = a; dpos += [i, i]
            if coef == 0:
                continue
            if (len(st.B) * (odd % 2)) % 2:
                sign = -sign
            perm = list(sigma) + list(st.B)
            if sum(1 for x in range(23) for y in range(x + 1, 23) if perm[x] > perm[y]) % 2:
                sign = -sign
            fpos = [i for i, it in enumerate(items) if it[0] == 'F' and it[1] == 1]
            if sum(sum(1 for f in fpos if f > dp) for dp in dpos) % 2:
                sign = -sign
            Cm = np.stack(cols + Ucols, axis=1)
            det = int(nmod_mat([[int(x) for x in row] for row in Cm], P).det()) if pair is None else pair_det(Cm, A1[pair])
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
        Sv[t], nt = S_m7(st, t)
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
        v, _ = S_m7(st, t0)
        vals.append(v * F % P * inv(detB(st, t0)) % P)
    return ratfit(ss, vals)


if __name__ == '__main__':
    mode = sys.argv[1] if len(sys.argv) > 1 else 't'
    t0_ = time.time()
    out = dict(prime=P, epos=EPOS, epair=list(JSET), bprime=BPRIME, m=M, pin=_os.environ.get('PIN', '0'), mode=mode)
    if mode == 't':
        for s in [int(x) for x in sys.argv[2:]] or [1]:
            r = t_orders(s)
            out['s%d' % s] = r
            print(json.dumps(r), round(time.time() - t0_, 1), flush=True)
    elif mode == 'one':
        st, F = make(1)
        for bp in ('K', 'same', 'mut'):
            t1 = time.time(); v = S_m7(st, 5, bp)
            out[bp] = v; print(bp, v, round(time.time() - t1, 1), flush=True)
    else:
        for t0 in [int(x) for x in _os.environ.get('T0S', '5,7').split(',')]:
            f = s_orders(t0)
            out['t%d' % t0] = f
            print('t0', t0, f, round(time.time() - t0_, 1), flush=True)
    out['seconds'] = round(time.time() - t0_, 1)
    json.dump(out, open(_os.environ.get('OUT', 'd8_kword7-%s-%s-e%d-j%s-pin%s.json' % (mode, BPRIME, EPOS, ''.join(map(str, JSET)), out['pin'])), 'w'), indent=1, default=str)
