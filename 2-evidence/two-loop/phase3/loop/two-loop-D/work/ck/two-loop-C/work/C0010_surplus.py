"""C10.1(b) (track C): the surplus-D part of the (5,1) sector of Omega o Q^17, exactly.

(5,1) = 401 m = 5 patterns (all N/omega-free) with one regulator row Theta_c.  Besides E1Theta (C0009_e1theta) there are
three surplus families with 10 loop D-rows (+ 23 U-rows = 33 for 32 pi's: one defect):
  S1: 5 b0 + 5 loop R1                               (1 pattern)
  S2: 1 b1a + 4 b0 + 4 loop R1 + 1 loop R0          (25 patterns)
  S3: 2 b1a + 3 b0 + 3 loop R1 + 2 loop R0          (100 patterns)
all externals R0.  Each c-number chain is evaluated by the engine-validated single-determinant form (C0010_defect):
    STr = (-1)^INV det[ (v_d ; w_{k_d,K_d,o_d}.v_d) ]_{33 columns},
w the defect functional (theta-derivation to the right + own theta-row), INV = #(D-row before odd field or Theta).
b1a pairs: 2-form (one pair) / 4-form (two pairs) contractions with the left null space of the other columns,
checked against the explicit expansion over X (mode 'checkpairs').  r-signs: eps-saturated rule as in C0009_e1
(assignment in chain order, B (17), Theta slot c last).
Sign convention note: this file includes Theta among the odd items in INV (engine convention).  C0009_e1theta's
production code omitted Theta there, i.e. its values carry a global factor (-1)^9 = -1 relative to this convention.
"""
import os as _os, sys, json, time, itertools
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import numpy as np
from flint import nmod_mat
import C0008_localized as L
from C0008_localized import mmod, unit, Kof, interp_check
from C0009_e1theta import E1T, A6
from C0009_e1 import VERT_CHAIN
from C0010_defect import Defect, wrow, ZERO, dpart
from C0004_bghost import P, inv, bil, lowered, c_term, AX
import C0004_ckb as CK
from C0005_bcheck import XPoint, b0_vec
from C0005_sfcalc import R_tensors

PROP = [0, 4, 3, 2, 1]
EPS4 = [(p, (-1) ** sum(1 for a in range(4) for b in range(a + 1, 4) if p[a] > p[b])) for p in itertools.permutations(range(4))]


class FastDefect(Defect):
    def Jvec(self, k):
        if not hasattr(self, '_fv'):
            # per-field derivation vectors and the two row vectors
            self._fv = []
            for f in range(5):
                vec = np.zeros(32, dtype=object)
                for Z in range(32):
                    fl = list(self.base)
                    fl[f] = [term for (c, rows, M) in self.base[f] for term in dpart(c, rows, M, unit(Z))]
                    vec[Z] = self.I(fl + [self.thf])
                self._fv.append(vec % P)
            self._I0 = self.I(list(self.base))
            self._rb = np.array([self.I(list(self.base) + [[(1, [unit(Y)], ZERO)], self.thf]) for Y in range(32)], dtype=object)
            self._ra = np.array([self.I(list(self.base) + [self.thf, [(1, [unit(Y)], ZERO)]]) for Y in range(32)], dtype=object)
        if k in self.cache:
            return self.cache[k]
        if k <= 5:
            A = np.zeros(32, dtype=object)
            for f in range(k, 5):
                A = A + ((-1) ** sum(self.par[k:f])) * self._fv[f]
            sg = (-1) ** sum(self.par[k:5])
            A = A + sg * self._I0 * self.th.astype(object)
            B = sg * self._rb
        else:
            A = np.zeros(32, dtype=object)
            B = self._ra
        self.cache[k] = (A % P, B % P)
        return self.cache[k]


def nullvecs(cols, ncol):
    """left null space (as vectors n with n.col = 0) of the given 33-dim columns; returns (list, free positions)."""
    Nt = nmod_mat([[int(x) for x in c] for c in cols], P)          # ncol x 33
    R, rk = Nt.rref()
    piv = [next(j for j in range(33) if int(R[i, j])) for i in range(rk)]
    free = [j for j in range(33) if j not in piv]
    ns = []
    for f in free:
        v = np.zeros(33, dtype=np.int64); v[f] = 1
        for i, pj in enumerate(piv):
            v[pj] = (-int(R[i, f])) % P
        ns.append(v)
    return ns, free


def det33(cols):
    return int(nmod_mat([[int(c[i]) for c in cols] for i in range(33)], P).det())


def ext(v, W):
    v = np.array(v, dtype=np.int64) % P
    return np.concatenate([v, [int(W.astype(object).dot(v.astype(object)) % P)]])


def pair_value(others, pairs):
    """sum over X (and Y) of det[others | e~_X, (A[X])~ | ...] for 1 or 2 b1a pairs; pairs = [(A, W)], W the 33rd row."""
    npair = len(pairs)
    ns, free = nullvecs(others, len(others))
    if len(ns) != 2 * npair:
        return 0
    Z = [unit(f, 33) for f in free]
    dz = det33(others + Z)
    if npair == 1:
        n1, n2 = ns
        den = (int(n1 @ Z[0]) * int(n2 @ Z[1]) - int(n1 @ Z[1]) * int(n2 @ Z[0])) % P
        kap = dz * inv(den) % P
        A, W = pairs[0]
        Et = lambda n: (n[:32].astype(object) + int(n[32]) * W.astype(object)) % P     # E~^T n
        a, b = Et(n1), Et(n2)
        Ao = A.astype(object)
        return kap * int((a.dot(Ao).dot(b) - b.dot(Ao).dot(a)) % P) % P
    N = np.array(ns, dtype=object)                                   # 4 x 33
    NZ = nmod_mat([[int(N[i].dot(np.array(Z[j], dtype=object)) % P) for j in range(4)] for i in range(4)], P).det()
    kap = dz * inv(int(NZ)) % P
    G = []
    for (A, W) in pairs:
        Pm = (N[:, :32] + np.outer(N[:, 32], W.astype(object))) % P   # 4 x 32: P = N E~
        G.append(Pm.dot(A.astype(object)).dot(Pm.T) % P)               # P A P^T
    s = 0
    for (p, sg) in EPS4:
        s += sg * G[0][p[0], p[1]] * G[1][p[2], p[3]]
    return kap * int(s % P) % P


class Surplus(E1T):
    def opdata(self, t, slots):
        lam = self.lam(t)
        lb = self.lb
        pts = {}

        def pt_k(klow):
            key = tuple(int(x) for x in klow)
            if key not in pts:
                pts[key] = XPoint(lam, lb, [self.rbasis[a] for a in slots[:4]], klow)
            return pts[key]
        pt0 = pt_k(self.k_low[0])
        ie, Mu = pt0.ie, pt0.Mu
        Llow = lowered(bil(lam, lam, 2), (0, 1))
        V1num, _, _ = R_tensors(Mu, [bil(lb, self.rbasis[a], 2) for a in slots[:4]], lam)
        V1 = {a: V1num(bil(lb, self.rbasis[a], 2)) * ie % P * ie % P for a in slots}
        A1 = {}
        for a in slots:
            ptA = XPoint(lam, lb, [self.rbasis[a]], self.k_low[0])
            Am, _ = CK.b1_ops(ptA, c_term(ptA, CK.b1_piece, 1, [0]))
            A1[a] = (-Am) % P
        b0v = [b0_vec(pt_k(kl), pt_k(kl).ie * pt_k(kl).Ml % P) for kl in self.k_low]
        Cj = []
        for j in range(5):
            R0e = ie * (Mu.astype(object).dot(self.p_low[j].astype(object)) % P) % P
            Cj.append(np.array([int(sum(int(Llow[a, b]) * int(R0e[a]) for a in AX) % P) for b in AX], dtype=np.int64))
        MuK = [(Mu.astype(object).dot(self.k_low[j].astype(object)) % P) for j in range(5)]
        loopR0 = [int(ie * int(sum(int(Cj[j][b]) * int(MuK[j][b]) for b in AX) % P) % P) for j in range(5)]
        w = {(j, a): ((-1) * sum(int(Cj[j][b]) * V1[a][b] for b in AX)) % P for j in range(5) for a in slots}
        return dict(A1=A1, b0v=b0v, loopR0=loopR0, w=w)

    def patterns(self, fams):
        out = []
        if 'S1' in fams:
            out.append(('S1', (), ()))
        if 'S2' in fams:
            for ib in range(5):
                for r0 in range(5):
                    out.append(('S2', (ib,), (r0,)))
        if 'S3' in fams:
            for ibs in itertools.combinations(range(5), 2):
                for r0s in itertools.combinations(range(5), 2):
                    out.append(('S3', ibs, r0s))
        return out

    def omega_surplus(self, t, fams=('S1', 'S2', 'S3'), mode='Lambda', checkpairs=False):
        Bset = [b for b in range(23) if b not in A6]
        Ucols = [(u[0] + t * u[1]) % P for u in self.Upar]
        Kc = Kof(self.k_low[0])
        par = [0 if vj == self.lamv else 1 for vj in VERT_CHAIN]
        Klist = [Kof(k) for k in self.k_low]
        total, nterm = 0, 0
        checks = []
        for c in A6:
            slots = [a for a in A6 if a != c]
            od = self.opdata(t, slots)
            df = FastDefect(self, t, self.theta_row(c), mode)
            WU = wrow(df, 6, Kc, 0)
            Uext = [ext(u, WU) for u in Ucols]
            for fam, ibs, r0s in self.patterns(fams):
                # items in chain order with (k fields to the left, o odd items to the right, K)
                items = []
                for pos in range(5):
                    prop = PROP[pos]
                    vj = VERT_CHAIN[pos]
                    oright_b = sum(par[pos:]) + 1                      # odd fields from pos on + Theta
                    if prop in ibs:
                        items.append(('B1a', prop, pos, oright_b))
                    else:
                        items.append(('D', prop, pos, oright_b))
                    items.append(('F', par[pos]))
                    oright_r = sum(par[pos + 1:]) + 1
                    if vj in r0s:
                        items.append(('R0', vj))
                    else:
                        items.append(('R1', vj, pos + 1, oright_r))
                coef0 = 1
                for it in items:
                    if it[0] == 'R0':
                        coef0 = coef0 * od['loopR0'][it[1]] % P
                if coef0 == 0:
                    continue
                Wcache = {}

                def W(k, ki, o):
                    key = (k, ki, o)
                    if key not in Wcache:
                        Wcache[key] = wrow(df, k, Klist[ki], o)
                    return Wcache[key]
                for sig in itertools.permutations(slots, 5):
                    sign = 1
                    odd = 0
                    ri = 0
                    cols, pairs, INV = [], [], 0
                    for it in items:
                        kd = it[0]
                        if kd == 'F':
                            odd += it[1]
                        elif kd == 'D':
                            cols.append(ext(od['b0v'][it[1]], W(it[2], it[1], it[3])))
                            INV += it[3]; odd += 1
                        elif kd == 'R1':
                            a = sig[ri]; ri += 1
                            if odd % 2:
                                sign = -sign
                            cols.append(ext(od['w'][(it[1], a)], W(it[2], it[1], it[3])))
                            INV += it[3]; odd += 1
                        elif kd == 'B1a':
                            a = sig[ri]; ri += 1
                            if odd % 2:
                                sign = -sign
                            pairs.append((od['A1'][a], W(it[2], it[1], it[3])))
                            INV += 2 * it[3]                           # two D-rows, odd count unchanged
                    perm = list(sig) + Bset + [c]
                    if sum(1 for x in range(23) for y in range(x + 1, 23) if perm[x] > perm[y]) % 2:
                        sign = -sign
                    if INV % 2:
                        sign = -sign
                    others = cols + Uext
                    if not pairs:
                        val = det33(others)
                    else:
                        val = pair_value(others, pairs)
                        if checkpairs and len(checks) < 4:
                            checks.append((fam, val, self.pair_bruteforce(others, pairs)))
                    total = (total + sign * coef0 % P * val) % P
                    nterm += 1
        if checkpairs:
            return total, nterm, checks
        return total, nterm

    @staticmethod
    def pair_bruteforce(others, pairs):
        """explicit expansion over X (and Y) with pair columns appended at the end (same column order as pair_value)."""
        tot = 0
        if len(pairs) == 1:
            A, W = pairs[0]
            for X in range(32):
                if np.any(A[X] % P):
                    tot = (tot + det33(others + [ext(unit(X), W), ext(A[X], W)])) % P
            return tot
        (A1, W1), (A2, W2) = pairs
        for X in range(32):
            if not np.any(A1[X] % P):
                continue
            for Y in range(32):
                if np.any(A2[Y] % P):
                    tot = (tot + det33(others + [ext(unit(X), W1), ext(A1[X], W1), ext(unit(Y), W2), ext(A2[Y], W2)])) % P
        return tot


if __name__ == '__main__':
    t0 = time.time()
    st = Surplus(Aprime=A6[:5])
    mode = sys.argv[2] if len(sys.argv) > 2 else 'run'
    if mode == 'checkpairs':
        # pair contractions against the explicit expansion, on the first terms of S2 and S3 (one slot c)
        ok = []
        t = 5
        c = A6[0]
        slots = [a for a in A6 if a != c]
        od = st.opdata(t, slots)
        df = FastDefect(st, t, st.theta_row(c))
        Ucols = [(u[0] + t * u[1]) % P for u in st.Upar]
        WU = wrow(df, 6, Kof(st.k_low[0]), 0)
        Uext = [ext(u, WU) for u in Ucols]
        rng = np.random.default_rng(3)
        for trial in range(3):
            for npair in (1, 2):
                base = [ext(rng.integers(0, P, 32), wrow(df, int(rng.integers(0, 6)), Kof(st.k_low[int(rng.integers(0, 5))]), int(rng.integers(0, 5)))) for _ in range(10 - 2 * npair)]
                prs = []
                for q in range(npair):
                    a = slots[int(rng.integers(0, 5))]
                    prs.append((od['A1'][a], wrow(df, int(rng.integers(0, 6)), Kof(st.k_low[int(rng.integers(0, 5))]), int(rng.integers(0, 5)))))
                v1 = pair_value(base + Uext, prs)
                v2 = Surplus.pair_bruteforce(base + Uext, prs)
                ok.append(dict(npair=npair, contraction=v1, explicit=v2, agree=(v1 == v2)))
                print(ok[-1], round(time.time() - t0, 1), flush=True)
        json.dump(dict(prime=P, checks=ok), open('C0010-pairs-check%s.json' % L.H.SUF, 'w'), indent=1)
        sys.exit(0)
    if mode == 'time':
        for fam in ('S1', 'S2', 'S3'):
            tt = time.time()
            v, n = st.omega_surplus(5, fams=(fam,))
            print(fam, 'value', v, 'terms', n, 'seconds', round(time.time() - tt, 1), flush=True)
        sys.exit(0)
    MODE = _os.environ.get('MODE', 'Lambda')
    FAMS = tuple(_os.environ.get('FAMS', 'S1,S2,S3').split(','))
    NS = int(_os.environ.get('NS_PTS', '20'))
    ts = list(range(2, 2 + NS + 3))
    vals = {}
    for i, t in enumerate(ts):
        vals[t], n = st.omega_surplus(t, fams=FAMS, mode=MODE)
        print('t', t, 'Omega_surplus', vals[t], 'terms', n, round(time.time() - t0, 1), flush=True)
    co, ok = interp_check(vals, ts[:NS], ts[NS:], 0)
    low = next((e for e, x in enumerate(co) if x), None)
    Om = np.random.default_rng(2026112005).integers(-5, 6, (23, 32)) % P
    Bv = {}
    for t in range(2, 26):
        Uc = [(u[0] + t * u[1]) % P for u in st.Upar]
        Bv[t] = int(nmod_mat([[int(x) for x in row] for row in mmod(Om, np.stack(Uc, axis=1))], P).det())
    Bc, Bok = interp_check(Bv, list(range(2, 22)), list(range(22, 26)), 0)
    vB = next(e for e, x in enumerate(Bc) if x)
    tm5 = co[2] * inv(Bc[7]) % P if (len(co) > 2 and vB == 7) else None
    print('Omega_surplus(%s, mode %s) polynomial verified' % (','.join(FAMS), MODE), ok, 'degree', len(co) - 1,
          'lowest power', low, 'coefficients t^0..t^3:', co[:4])
    print('t^-5 coefficient of Omega_surplus / det B:', tm5, ' (more singular:', any(co[e] for e in range(min(2, len(co)))), ')')
    json.dump(dict(prime=P, A6=list(A6), fams=list(FAMS), mode=MODE, verified=ok, coeffs=co, lowest=low,
                   detB_order=vB, tminus5_over_detB=tm5, convention='INV includes Theta (engine); E1Theta files carry -1',
                   seconds=round(time.time() - t0, 1)),
              open('C0010-surplus-%s%s%s.json' % ('-'.join(FAMS), '' if MODE == 'Lambda' else '-' + MODE, L.H.SUF), 'w'), indent=1)
