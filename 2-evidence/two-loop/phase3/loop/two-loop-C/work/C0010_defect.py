"""C10.1(b) (track C): the one-defect factorization of chains with 33 D-rows (10 loop D-rows + 23 U-rows) for 32 pi's,
fields (four odd legs, even Lambda) and one regulator row Theta, checked against the Wick-Pfaffian engine (C0007_wick).

Exactly one D-row d (the defect) does not saturate a pi.  It acts as the odd theta-derivation v_d.d on everything to
its right (fields, Theta) and contributes its own theta-row r_d = -1/2 v_d^T K_d theta at its position:
    J_d = sum_{f right of d} (-1)^{pi(between)} I(f -> v.d f) + (-1)^{pi(fields right of d)} (v.Theta) I(no Theta)
          + (-1)^{pi(fields right of d)} I(fields, r_d, Theta)                      [U-row defects: I(fields, Theta, r_d)]
    STr = sum_d sign_d * det[the other 32 D-columns in chain order] * J_d,
with sign_d = (-1)^{inv_d + a*nD_before(d) + b*nodd_before(d) + c*nD_after(d)} * g, inv_d = #(D-row != d before an odd
item; odd items = odd fields and Theta); (a, b, c, g) fixed here against the engine (mode 'fit') and then used.
All 33 minors from one null vector of the 32 x 33 column matrix (one rref + one det per chain).
"""
import os as _os, sys, json, itertools, time
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import numpy as np
from flint import nmod_mat
import C0008_localized as L
from C0008_localized import mmod, unit, Kof
from C0009_e1theta import E1T, A6
from C0009_e1 import VERT_CHAIN
from C0004_bghost import P, inv

ZERO = np.zeros((32, 32), dtype=np.int64)


def dpart(c, rows, M, v):
    """(v.d) of c prod(rows.theta) exp(1/2 theta M theta): list of (coef, rows, M) (apply_lin without the s.theta term)."""
    out = []
    r = len(rows)
    for i in range(r):
        lv = int(np.dot(rows[i].astype(object), v.astype(object)) % P)
        if lv:
            out.append(((-1) ** i * c * lv % P, [rows[k] for k in range(r) if k != i], M))
    mrow = mmod(v.reshape(1, 32), M % P).reshape(32)
    out.append(((-1) ** r * c % P, list(rows) + [mrow], M))
    return out


class Defect:
    def __init__(self, st, t, theta_row, mode='Lambda'):
        self.st = st
        self.t = t
        self.base = st.base_fields(t, mode)               # 5 fields in chain order (V4, V3, V2, V1, V0)
        self.par = [0 if vj == st.lamv else 1 for vj in VERT_CHAIN]
        self.th = theta_row
        self.thf = [(1, [theta_row], ZERO)]
        self.cache = {}

    def I(self, fields):
        return self.st.integrate(fields)

    def Jvec(self, k):
        """linear functionals for a defect with k fields to its left: J = A.v + B.r  (r = theta-row coefficients).
        k = 5: after all fields but before Theta (operator D-rows after V0); k = 6: U-rows (after Theta)."""
        if k in self.cache:
            return self.cache[k]
        A = np.zeros(32, dtype=object)
        B = np.zeros(32, dtype=object)
        if k <= 5:
            for f in range(k, 5):
                sg = (-1) ** sum(self.par[k:f])
                for Z in range(32):
                    fl = list(self.base)
                    fl[f] = [term for (c, rows, M) in self.base[f] for term in dpart(c, rows, M, unit(Z))]
                    A[Z] = (A[Z] + sg * self.I(fl + [self.thf])) % P
            sg = (-1) ** sum(self.par[k:5])
            I0 = self.I(list(self.base))
            A = (A + sg * I0 * self.th.astype(object)) % P
            for Y in range(32):
                B[Y] = sg * self.I(list(self.base) + [[(1, [unit(Y)], ZERO)], self.thf]) % P
        else:
            for Y in range(32):
                B[Y] = self.I(list(self.base) + [self.thf, [(1, [unit(Y)], ZERO)]]) % P
        self.cache[k] = (A % P, B % P)
        return self.cache[k]

    def J(self, k, v, K):
        A, B = self.Jvec(k)
        r = mmod(np.array(v, dtype=np.int64).reshape(1, 32), ((-inv(2)) * K) % P).reshape(32)
        return int((A.dot(np.array(v, dtype=object)) + B.dot(r.astype(object))) % P)


def minors33(cols):
    """Delta_d = det of the 32 columns other than d (in order), for all d, from the null vector of the 32 x 33 matrix."""
    Mt = nmod_mat([[int(x) for x in c] for c in cols], P)          # 33 x 32 (rows = columns of M)
    # null vector of M (32 x 33): left null vector of Mt
    Mm = nmod_mat([[int(cols[j][i]) for j in range(33)] for i in range(32)], P)
    R, rk = Mm.rref()
    if rk < 32:
        return [0] * 33
    piv = [next(j for j in range(33) if int(R[i, j])) for i in range(rk)]
    free = [j for j in range(33) if j not in piv][0]
    n = np.zeros(33, dtype=np.int64); n[free] = 1
    for i, pj in enumerate(piv):
        n[pj] = (-int(R[i, free])) % P
    # scale: Delta_d = (-1)^d c n_d; fix c from one explicit determinant
    d0 = next(d for d in range(33) if n[d])
    D0 = int(nmod_mat([[int(cols[j][i]) for j in range(33) if j != d0] for i in range(32)], P).det())
    c = D0 * pow(-1, d0) * inv(int(n[d0])) % P
    return [((-1) ** d * c * int(n[d])) % P for d in range(33)]


def defect_strace(df, items, Ucols, Kc, abcg):
    """items: chain list of ('D', v, K) and ('F', f) (fields by chain index); then Theta; then U-rows with Kc."""
    a, b, c, g = abcg
    Drows = []         # (v, K, k = fields to the left, index in items)
    odd_items = []     # positions of odd items in the full order (items + Theta)
    for i, it in enumerate(items):
        if it[0] == 'D':
            nf = sum(1 for x in items[:i] if x[0] == 'F')
            Drows.append((it[1], it[2], nf, i))
        elif df.par[it[1]]:
            odd_items.append(i)
    nI = len(items)
    odd_items.append(nI)                                # Theta
    for u in Ucols:
        Drows.append((u, Kc, 6, nI + 1))
    cols = [d[0] for d in Drows]
    Dl = minors33(cols)
    tot = 0
    for d, (v, K, k, pos) in enumerate(Drows):
        if not Dl[d]:
            continue
        others = [x for e, x in enumerate(Drows) if e != d]
        invd = sum(sum(1 for o in odd_items if o > x[3]) for x in others)
        nDb = d
        nDa = 32 - d
        nob = sum(1 for o in odd_items if o < pos)
        s = (invd + a * nDb + b * nob + c * nDa) % 2
        Jd = df.J(k, v, K)
        tot = (tot + (-1) ** s * Dl[d] * Jd) % P
    return g * tot % P


def engine_strace(df, items, Ucols, Kc):
    import C0007_wick as W
    from C0008_validate_loc import Dop_item
    eng = 0
    for combo in itertools.product(*df.base):
        chain, ctot = [], 1
        for it in items:
            if it[0] == 'D':
                chain.append(Dop_item(it[1], it[2]))
            else:
                cc, rows, M = combo[it[1]]
                ctot = ctot * cc % P
                chain += [('G', M.tolist())] + [('L', [int(x) for x in r], [0] * 32) for r in rows]
        chain.append(('L', [int(x) for x in df.th], [0] * 32))
        if ctot:
            eng = (eng + ctot * W.stra(32, chain + [Dop_item(u, Kc) for u in Ucols])) % P
    return eng


def random_items(st, rng, nD=10):
    Ks = [Kof(k) for k in st.k_low]
    pos = sorted(rng.integers(0, 6, nD).tolist())
    items, p = [], 0
    for f in range(5):
        while p < nD and pos[p] == f:
            items.append(('D', rng.integers(0, P, 32), Ks[int(rng.integers(0, 5))])); p += 1
        items.append(('F', f))
    while p < nD:
        items.append(('D', rng.integers(0, P, 32), Ks[int(rng.integers(0, 5))])); p += 1
    return items


if __name__ == '__main__':
    t0 = time.time()
    st = E1T(Aprime=A6[:5])
    t = 5
    df = Defect(st, t, st.theta_row(A6[0]))
    Ucols = [(u[0] + t * u[1]) % P for u in st.Upar]
    Kc = Kof(st.k_low[0])
    rng = np.random.default_rng(int(_os.environ.get('VSEED', '17')))
    N = int(_os.environ.get('NCHK', '6'))
    cases = [random_items(st, rng) for _ in range(N)]
    engs = [engine_strace(df, it, Ucols, Kc) for it in cases]
    print('engine values', engs, round(time.time() - t0, 1), flush=True)
    good = []
    for abcg in itertools.product((0, 1), (0, 1), (0, 1), (1, P - 1)):
        vals = [defect_strace(df, it, Ucols, Kc, abcg) for it in cases]
        if all(v == e for v, e in zip(vals, engs)):
            good.append(abcg)
    print('sign conventions matching all', N, 'cases (nonzero engine values: %d):' % sum(1 for e in engs if e), good,
          round(time.time() - t0, 1), flush=True)
    json.dump(dict(prime=P, t=t, engine=engs, matching=good, cases=N), open('C0010-defect-fit%s.json' % L.H.SUF, 'w'), indent=1)


def wrow(df, k, K, o):
    """the 33rd-row functional for a D-row with k fields to its left, theta-part K, o odd items to its right."""
    A, B = df.Jvec(k)
    Kh = ((-inv(2)) * K) % P
    w = (A + Kh.astype(object).dot(B)) % P
    return np.array(((-1) ** o) * w % P, dtype=np.int64)


def strace33(df, items, Ucols, Kc):
    """single-determinant form: STr = (-1)^INV det[ (v_d ; w_d(v_d)) ]_{d = 1..33}, checked against defect_strace."""
    odd = [i for i, it in enumerate(items) if it[0] == 'F' and df.par[it[1]]] + [len(items)]
    cols, INV = [], 0
    for i, it in enumerate(items):
        if it[0] == 'D':
            k = sum(1 for x in items[:i] if x[0] == 'F')
            o = sum(1 for x in odd if x > i)
            INV += o
            w = wrow(df, k, it[2], o)
            cols.append(np.concatenate([it[1] % P, [int(w.astype(object).dot(it[1].astype(object)) % P)]]))
    for u in Ucols:
        w = wrow(df, 6, Kc, 0)
        cols.append(np.concatenate([u % P, [int(w.astype(object).dot(u.astype(object)) % P)]]))
    d = int(nmod_mat([[int(c[i]) for c in cols] for i in range(33)], P).det())
    return (-1) ** (INV % 2) * d % P
