"""C5.2(b) (track C): engine stage 1 -- CK operators acting on actual on-shell external superfields.

Superfield calculus at a point (lambda, lbar, r-slots), exact mod P:
  theta-dependence: alternating forms on slots via the C0003 recursion engine (2305.19898 eqs. 4.12-4.20);
     the Engine's slot list is  base test slots + [lambda] + the 32 unit vectors e_X, so that any D_v = v^X D_X acts as
     (D_v F)(S) = sum_X v^X F([e_X] + S) + sum_i (-1)^i m_v(u_i) F(S - u_i),  m_v(u) = (sQ/2) k_a (v C G^a u);
  lambda-derivatives (the N-parts of R): ambient directional derivative of the cubic polynomial U(lambda) along the
     tangent vector field v = c2^a_ij w^ij(lambda), by exact interpolation at lambda + tau v, tau = 0..3 (legitimate
     because the N-operators are gauge invariant);
  r-dependence: alternating r-forms on explicit r-slots (vectors of R_lbar);  s = r d/dlbar acts on the lbar-dependence
     of the coefficients (M -> 2P(s), P(t) -> B(s,t), eta -> 2 phi(s)).
Test (C5.2(b)): on A's flux externals, the identity  (lambda g_ab lambda) Q (R^a U) = 0  order by order in r (r^1: R0
against R1; r^2: R1 against the two N-structures K1, K2 of R2), with the four R-coefficients free.  The null space must
be one-dimensional and reproduce C0003's operator-level normalisation (R0, R1, K1, K2) = (1, -1, 4/3, -8/9) up to the
fixed slot-convention factors.  This tests the D-action on actual theta-expansions, the lambda-derivative scheme and the
r/s bookkeeping that the loop engine needs.
"""
import os as _os, sys
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import itertools, json, time
import numpy as np
from C0004_bghost import *          # P (20-bit), bil, formvecs, lowered, ein, inv, SF, K, G, C, ETA, AX, nmod_mat, rat

SQ = -1


def R_tensors(Mu, Pu_list, lam):
    """R1 vector numerators and the two R2 structures K1, K2 (upper), C0003/C0004 conventions, without eta powers.
    Mu, Pu_list: upper (lbar g lbar), (lbar g r_s).  Returns (V1num(s) -> [a, Z], K1num(s,t) -> [a,i,j], K2num(s,t))."""
    y = formvecs(lam, 3); yl = lowered(y, (0, 1, 2))
    V5l = lowered(bil(lam, lam, 5), (0, 1, 2, 3, 4))

    def V1num(Pu):
        L1u = (np.einsum('ab,cd->abcd', Mu, Pu) - np.einsum('ab,cd->abcd', Pu, Mu)) % P
        return ein([('abcd', L1u), ('bcdZ', yl)], 'aZ')

    def L2u(X1, X2, X3):
        out = 0
        mats = (X1, X2, X3)
        for perm in itertools.permutations(range(3)):
            A_, B_, C_ = mats[perm[0]], mats[perm[1]], mats[perm[2]]
            out = (out + SF.psign(list(perm)) * ein([('ab', A_), ('cd', B_), ('ef', C_)], 'abcdef')) % P
        return out

    def K12(L2):
        K1 = lowered(ein([('abcdef', L2), ('bcdei', V5l)], 'aif'), (2,))
        K2 = 0
        Ld = lowered(L2, (5,))
        for pos, sg in ((1, 1), (2, -1), (3, 1), (4, -1)):
            fl = 'bcde'[pos - 1]
            rest = ''.join(x for x in 'bcde' if x != fl)
            Tdiag = np.einsum('abcde' + fl + '->abcde', Ld) % P
            K2 = (K2 + sg * ein([('abcde', Tdiag), (rest + 'ij', V5l)], 'aij')) % P
        return K1 % P, K2 * inv(4) % P
    return V1num, L2u, K12


class Setup:
    def __init__(self, seed, ext=0, nbase=4, nr=2):
        import C0003_superfields as S3
        rng = np.random.default_rng(seed)
        fx, p, k = S3.line_momenta()
        self.plow = (S3.S * np.array(p[ext], dtype=np.int64)) % P
        pol = fx.POLS[ext]
        self.c3 = S3.threeform([(tuple(sorted(pol)), S3.psign([sorted(pol).index(x) for x in pol]))])
        self.consts = (S3.build_KT(self.plow), S3.build_KR(self.plow))
        self.S3 = S3
        self.lam = S3.randpure(rng) % P
        lb_exact = S3.randpure(rng)
        self.lb = lb_exact % P
        rb = K.r_basis(lb_exact)
        self.rs = [sum(int(rng.integers(-3, 4)) * v for v in rb) % P for _ in range(nr)]
        self.base = [rng.integers(-6, 7, 32) % P for _ in range(nbase)]
        self.nb = nbase
        self.Mu = bil(self.lb, self.lb, 2)
        self.Pu = [bil(self.lb, s, 2) for s in self.rs]
        self.Bu = {(i, j): bil(self.rs[i], self.rs[j], 2) for i in range(nr) for j in range(nr)}
        self.Ll = bil(self.lam, self.lam, 2)
        self.Llow = lowered(self.Ll, (0, 1))
        self.eta = int(np.sum(self.Ll * lowered(self.Mu, (0, 1))) % P)
        self.ie = inv(self.eta)
        self.phi = [int(np.sum(self.Ll * lowered(pu, (0, 1))) % P) for pu in self.Pu]   # (1/2) d eta along r_s
        self.V1num, self.L2u, self.K12 = R_tensors(self.Mu, self.Pu, self.lam)
        units = [np.eye(32, dtype=np.int64)[X] for X in range(32)]
        self.E = self.S3.Engine(P, self.lam, self.base + [self.lam] + units, self.plow, sQ=SQ, consts=self.consts, c3=self.c3)
        self.iL = self.nb                       # slot index of lambda
        self.iE = lambda X: self.nb + 1 + X     # slot index of e_X
        self.mcache = {}

    # ---------------------------------------------------------------- theta calculus
    def U(self, ids, E=None):
        E = E or self.E
        if len(set(ids)) < len(ids):
            return 0
        return int(E.U(list(ids))[0]) % P

    def slotvec(self, i):
        if i <= self.nb:
            return (self.base + [self.lam])[i]
        e = np.zeros(32, dtype=np.int64); e[i - self.nb - 1] = 1
        return e

    def m(self, v, u):
        val = sum(int(self.plow[a]) * int(v.dot(C).dot(G[a]).dot(u) % P) for a in AX) % P
        return SQ * val * inv(2) % P

    def D(self, v, S, F):
        """(D_v F)(S) for a theta-form F given as a function of an ordered list of slot indices (allowing e_X)."""
        out = 0
        for X in range(32):
            if v[X]:
                out = (out + int(v[X]) * F([self.iE(X)] + list(S))) % P
        for pos, i in enumerate(S):
            rest = [j for j in S if j != i]
            term = self.m(v, self.slotvec(i)) * F(rest) % P
            out = (out + (term if pos % 2 == 0 else -term)) % P
        return out

    def Dlam(self, S, F):
        """q = D_lambda: uses the lambda slot directly (no unit-vector expansion)."""
        out = F([self.iL] + list(S))
        for pos, i in enumerate(S):
            rest = [j for j in S if j != i]
            term = self.m(self.lam, self.slotvec(i)) * F(rest) % P
            out = (out + (term if pos % 2 == 0 else -term)) % P
        return out % P

    # ---------------------------------------------------------------- lambda-derivative of U along v (cubic, exact)
    def dU(self, v, S):
        vals = []
        for tau in range(4):
            if tau == 0:
                vals.append(self.U(S))
                continue
            key = (tuple(int(x) for x in v), tau)
            if key not in self.mcache:
                lam_t = (self.lam + tau * v) % P
                self.mcache[key] = self.S3.Engine(P, lam_t, self.base + [self.lam], self.plow, sQ=SQ, consts=self.consts, c3=self.c3)
            vals.append(self.U(S, self.mcache[key]))
        f0, f1, f2, f3 = vals
        return (-11 * f0 + 18 * f1 - 9 * f2 + 2 * f3) * inv(6) % P


def r_check(seed, ext=0, nbase=4):
    """Rows of (lambda g_ab lambda) Q(R^a U) = 0 at r^1 and r^2; columns (R0, R1, K1, K2)."""
    st = Setup(seed, ext, nbase, nr=2)
    ie = st.ie
    Mk = ein([('ab', st.Mu), ('b', st.plow)], 'a')                      # M^{ab} k_b
    rows = []
    subsets = [list(c) for n in (2, 3, 4) for c in itertools.combinations(range(nbase), n)]
    # ---- r^1, slot s = 0:   q[c1 Y1(s)] + s[c0 Y0](s) = 0
    s = 0
    V1 = st.V1num(st.Pu[s]) * ie % P * ie % P                         # [a, Z]
    dR0 = ((-2 * st.phi[s]) * ie % P * ie % P * Mk + 2 * ie * ein([('ab', st.Pu[s]), ('b', st.plow)], 'a')) % P
    for b in AX:
        wa = st.Llow[:, b]                                               # (lambda g_ab lambda), a free
        vY1 = sum(int(wa[a]) * V1[a] for a in AX) % P                    # D-vector of Y1^b
        cR0 = int(sum(int(wa[a]) * int(dR0[a]) for a in AX) % P)
        for S in subsets:
            # q (D_v U)(S) = (D_v U)([lambda] + S) + m-terms  -> evaluate D_v U on a list that may contain lambda
            F = lambda T, v=vY1: st.D(v, T, st.U)
            q1 = st.Dlam(S, F)
            s0 = cR0 * st.U(S) % P
            rows.append(('r1', [s0, q1, 0, 0]))
    # ---- r^2, slots (0, 1):  q[cK1 Y2_K1 + cK2 Y2_K2](0,1) + s[c1 Y1](0,1) = 0
    i3 = pow(ie, 3, P)
    L2 = (st.L2u(st.Mu, st.Pu[0], st.Pu[1]) - st.L2u(st.Mu, st.Pu[1], st.Pu[0])) % P
    K1, K2 = st.K12(L2)
    w = formvecs(st.lam, 2)
    vK1 = ein([('aij', K1), ('ijZ', w)], 'aZ') * i3 % P                   # [a, Z] lambda-direction per a
    vK2 = ein([('aij', K2), ('ijZ', w)], 'aZ') * i3 % P

    def dV1(s0, s1):
        """d/ds0 of eta^-2 (M P(s1) - P(s1) M)(lambda g_bcd D):  vector [a, Z]."""
        num = st.V1num(st.Pu[s1])
        y = formvecs(st.lam, 3); yl = lowered(y, (0, 1, 2))
        P0, P1, B01 = st.Pu[s0], st.Pu[s1], st.Bu[(s0, s1)]
        L = (2 * np.einsum('ab,cd->abcd', P0, P1) - 2 * np.einsum('ab,cd->abcd', P1, P0)
             + np.einsum('ab,cd->abcd', st.Mu, B01) - np.einsum('ab,cd->abcd', B01, st.Mu)) % P
        dnum = ein([('abcd', L), ('bcdZ', yl)], 'aZ')
        return ((-2) * 2 * st.phi[s0] % P * pow(ie, 3, P) % P * num + ie * ie % P * dnum) % P
    sV1 = (dV1(0, 1) - dV1(1, 0)) % P
    for b in AX:
        wa = st.Llow[:, b]
        vs1 = sum(int(wa[a]) * sV1[a] for a in AX) % P
        dk1 = sum(int(wa[a]) * vK1[a] for a in AX) % P
        dk2 = sum(int(wa[a]) * vK2[a] for a in AX) % P
        for S in subsets:
            sY1 = st.D(vs1, S, st.U)
            qK1 = st.Dlam(S, lambda T, d=dk1: st.dU(d, T))
            qK2 = st.Dlam(S, lambda T, d=dk2: st.dU(d, T))
            rows.append(('r2', [0, sY1, qK1, qK2]))
    return rows


def solve(rows):
    names = ['R0', 'R1', 'K1', 'K2']
    A = [r for _, r in rows if any(r)]
    M = nmod_mat(A, P)
    R, rk = M.rref()
    piv = [next(j for j in range(4) if int(R[i, j])) for i in range(rk)]
    free = [j for j in range(4) if j not in piv]
    sols = []
    for f in free:
        v = [0] * 4; v[f] = 1
        for i, pj in enumerate(piv):
            v[pj] = (-int(R[i, f])) % P
        if v[0]:
            iv = inv(v[0]); v = [x * iv % P for x in v]
        sols.append({names[j]: rat(v[j]) for j in range(4) if v[j]})
    return rk, sols, len(A)


if __name__ == '__main__':
    t0 = time.time()
    rows = []
    per = {}
    for seed in (1, 2):
        r = r_check(seed)
        rk, sols, n = solve(r)
        per[seed] = dict(rows=n, rank=rk, null_space=sols)
        print(seed, per[seed], round(time.time() - t0, 1), flush=True)
        rows += r
    rk, sols, n = solve(rows)
    out = dict(prime=P, per_point=per, joint=dict(rows=n, rank=rk, null_space=sols),
               expected_operator_level='C0003: (R0, R1, K1, K2) = (1, -1, 4/3, -8/9) in its slot conventions',
               seconds=round(time.time() - t0, 1))
    print(json.dumps(out, indent=1))
    json.dump(out, open('C0005-sfcalc.json' if P == 1048573 else 'C0005-sfcalc-p2.json', 'w'), indent=1)
