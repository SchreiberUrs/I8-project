"""C6.2(h) (track C): Gaussian (pure-spinor) form of the plane-wave externals and the bordered-Pfaffian formula for
their Berezin integrals, checked exactly mod P against brute force on actual 11D externals.

(1) gauss_form(Psi): for a pure spinor Psi in Lambda(C^n) (dense, mask basis, ordered products), return c, linear forms
    l_1..l_r (rows) and an antisymmetric M with  Psi = c l_1(theta) ... l_r(theta) exp(sum_{i<j} M_ij theta^i theta^j),
    verified by exact reconstruction.
(2) Berezin integral, convention  int d^n theta  theta^0 theta^1 ... theta^{n-1} = 1:
        int (a_1.theta)...(a_p.theta) exp(sum_{i<j} M_ij theta^i theta^j) = (-1)^{p(p-1)/2} Pf [[M, A^T], [-A, 0]]
    (A = rows a_k).  Proof: border with Grassmann eta^k, exp(sum_k (a_k.theta) eta^k) = prod_k (1 + (a_k.theta) eta^k),
    reorder.  Checked against brute force on random data and on products of actual externals
    (Psi_0, its q-descendants, theta-monomial insertions) in Lambda(C^16).
"""
import os as _os, sys
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import json, time, itertools
import numpy as np
from flint import nmod_mat
import C0006_halfsusy11 as H
from C0006_vacclass import cone_points
import C0006_phi as F

P = H.P
inv = lambda a: pow(int(a) % P, P - 2, P)


def pf(A):
    """Pfaffian mod P of an antisymmetric matrix (list of lists / array), by skew congruence elimination."""
    A = [[int(x) % P for x in row] for row in A]
    n = len(A)
    if n % 2:
        return 0
    res = 1
    for k in range(0, n, 2):
        piv = next((j for j in range(k + 1, n) if A[k][j]), None)
        if piv is None:
            return 0
        if piv != k + 1:
            A[k + 1], A[piv] = A[piv], A[k + 1]
            for row in A:
                row[k + 1], row[piv] = row[piv], row[k + 1]
            res = -res
        p = A[k][k + 1]
        res = res * p % P
        ip = inv(p)
        for i in range(k + 2, n):
            # kill A[k][i]:   row_i -= (A[k][i]/A[k][k+1]) row_{k+1},  same for column
            c = A[k][i] * ip % P
            if c:
                for j in range(n):
                    A[i][j] = (A[i][j] - c * A[k + 1][j]) % P
                for j in range(n):
                    A[j][i] = (A[j][i] - c * A[j][k + 1]) % P
            # kill A[k+1][i]: row_i -= (A[k+1][i]/A[k+1][k]) row_k
            d = A[k + 1][i] * inv(A[k + 1][k]) % P
            if d:
                for j in range(n):
                    A[i][j] = (A[i][j] - d * A[k][j]) % P
                for j in range(n):
                    A[j][i] = (A[j][i] - d * A[j][k]) % P
    return res % P


def berezin_pf(Arows, M, n):
    p = len(Arows)
    X = [[0] * (n + p) for _ in range(n + p)]
    for i in range(n):
        for j in range(n):
            X[i][j] = int(M[i][j]) % P
    for k, a in enumerate(Arows):
        for i in range(n):
            X[i][n + k] = int(a[i]) % P
            X[n + k][i] = (-int(a[i])) % P
    s = -1 if (p * (p - 1) // 2) % 2 else 1
    return s * pf(X) % P


# ---------------------------------------------------------------- dense Grassmann algebra Lambda(C^n), generic n
class Gr:
    def __init__(self, n):
        self.n = n
        self.D = 1 << n
        m = np.arange(self.D)
        self.below = [np.array([bin(x & ((1 << i) - 1)).count('1') & 1 for x in range(self.D)]) for i in range(n)]
        self.pop = np.array([bin(x).count('1') for x in range(self.D)])

    def mul_gen(self, Fv, i):
        out = np.zeros(self.D, dtype=np.int64)
        m = np.arange(self.D)
        sel = ((m >> i) & 1) == 0
        sg = np.where(self.below[i][sel] == 0, 1, -1)
        out[m[sel] | (1 << i)] = (sg * Fv[sel]) % P
        return out

    def mul_lin(self, Fv, a):
        out = np.zeros(self.D, dtype=np.int64)
        for i in range(self.n):
            if a[i] % P:
                out = (out + int(a[i]) * self.mul_gen(Fv, i)) % P
        return out

    def exp2(self, M):
        E = np.zeros(self.D, dtype=np.int64); E[0] = 1
        for i in range(self.n):
            for j in range(i + 1, self.n):
                if M[i][j] % P:
                    E = (E + int(M[i][j]) * self.mul_gen(self.mul_gen(E, j), i)) % P
        return E

    def top(self, Fv):
        return int(Fv[self.D - 1] % P)

    def product(self, Fv, Gv):
        """full product F*G (only used for checks; O(3^n) avoided by expanding G in generators)."""
        out = np.zeros(self.D, dtype=np.int64)
        for y in np.nonzero(Gv)[0]:
            # F * theta^y: right multiplication by generators in increasing order
            T = Fv.copy()
            for b in range(self.n):
                if (y >> b) & 1:
                    # right multiply by theta^b: F theta^b = (-1)^{|F|} theta^b F on homogeneous parts
                    T = (self.mul_gen(T, b) * np.where(self.pop % 2 == 1, -1, 1)[np.arange(self.D) ^ 0]) % P
                    # (applied after mul_gen: element degree is now |F|+1; sign uses degree before -> fix below)
            out = (out + int(Gv[y]) * T) % P
        return out


def right_mul_gen(g, Fv, b):
    """F * theta^b."""
    pre = Fv * np.where(g.pop % 2 == 1, -1, 1)        # (-1)^{|F|} per component, then theta^b * (...)
    return g.mul_gen(pre % P, b)


def top_of_product(g, Fv, Gv):
    """top coefficient of F*G (ordered product), vectorised: sum_x F[x] G[~x] sign(x, ~x)."""
    full = g.D - 1
    xs = np.arange(g.D)
    comp = full ^ xs
    # sign of theta^x theta^comp -> ordered: count pairs (a in x, b in comp, a > b)
    inv_ = np.zeros(g.D, dtype=np.int64)
    for b in range(g.n):
        inb = (comp >> b) & 1
        higher = np.array([bin(x >> (b + 1)).count('1') for x in range(g.D)]) if False else None
    # direct but O(n 2^n)
    cnt = np.zeros(g.D, dtype=np.int64)
    for b in range(g.n):
        inb = ((comp >> b) & 1).astype(bool)
        hx = np.zeros(g.D, dtype=np.int64)
        for a in range(b + 1, g.n):
            hx += (xs >> a) & 1
        cnt += np.where(inb, hx, 0)
    sg = np.where(cnt % 2 == 0, 1, -1)
    return int(np.sum((Fv % P) * (Gv[comp] % P) % P * sg) % P)


def kernel_rows(cols, P=P):
    """null vectors (over F_P) of a matrix given as a list of dense columns of length D (compressed)."""
    D = len(cols[0]); k = len(cols)
    rng = np.random.default_rng(11)
    R = rng.integers(0, P, (k + 24, D))
    Mat = np.stack(cols, axis=1)
    comp = np.zeros((k + 24, k), dtype=np.int64)
    for s in range(0, D, 2048):
        comp = (comp + (R[:, s:s + 2048].astype(np.float64).dot(Mat[s:s + 2048].astype(np.float64)) % P).astype(np.int64)) % P
    Rr, rk = nmod_mat(comp.tolist(), P).rref()
    piv = [next(j for j in range(k) if int(Rr[i, j])) for i in range(rk)]
    out = []
    for f in [j for j in range(k) if j not in piv]:
        v = [0] * k; v[f] = 1
        for i, pj in enumerate(piv):
            v[pj] = (-int(Rr[i, f])) % P
        out.append(v)
    return out


def gauss_form(g, Psi):
    n = g.n
    ls = kernel_rows([g.mul_gen(Psi, i) for i in range(n)])
    for l in ls:
        assert not np.any(g.mul_lin(Psi, l) % P), 'spurious linear factor'
    r = len(ls)
    L = np.zeros(g.D, dtype=np.int64); L[0] = 1
    for l in ls:                                # L = l_1 ... l_r: right-multiply in order
        acc = np.zeros(g.D, dtype=np.int64)
        for i in range(n):
            if l[i]:
                acc = (acc + l[i] * right_mul_gen(g, L, i)) % P
        L = acc
    lowmask = [x for x in range(g.D) if g.pop[x] == r]
    j0 = next(x for x in lowmask if L[x] % P)
    c = int(Psi[j0]) * inv(L[j0]) % P
    assert all((int(Psi[x]) - c * int(L[x])) % P == 0 for x in lowmask), 'lowest part not proportional'
    L = c * L % P
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    hi = [x for x in range(g.D) if g.pop[x] == r + 2]
    cols = [g.mul_gen(g.mul_gen(L, j), i) for (i, j) in pairs]        # theta^i theta^j L  (even, = L theta^i theta^j)
    Aug = nmod_mat([[int(col[x]) for col in cols] + [int(Psi[x])] for x in hi], P)
    Rr, rk = Aug.rref()
    npc = len(cols)
    piv = [next(j for j in range(npc + 1) if int(Rr[i, j])) for i in range(rk)]
    assert npc not in piv, 'B not solvable'
    M = [[0] * n for _ in range(n)]
    for i, pj in enumerate(piv):
        a, b = pairs[pj]
        M[a][b] = int(Rr[i, npc]); M[b][a] = (-int(Rr[i, npc])) % P
    recon = np.zeros(g.D, dtype=np.int64)
    E = g.exp2(M)
    # L * E = E * L (E even); compute E * L by multiplying E with the linear forms on the right in order
    T = c * E % P
    for l in ls:
        acc = np.zeros(g.D, dtype=np.int64)
        for i in range(n):
            if l[i]:
                acc = (acc + l[i] * right_mul_gen(g, T, i)) % P
        T = acc
    # T = E l_1 ... l_r = l_1...l_r E  (E even)
    ok = bool(np.all((T - Psi) % P == 0))
    return c, ls, M, ok


if __name__ == '__main__':
    t0 = time.time()
    rng = np.random.default_rng(3)
    # ---- (a) random checks of the bordered-Pfaffian formula against brute force, n = 6, 8
    rnd = []
    for n in (6, 8):
        g = Gr(n)
        for p in range(0, n + 1, 1):
            for trial in range(2):
                M = [[0] * n for _ in range(n)]
                for i in range(n):
                    for j in range(i + 1, n):
                        v = int(rng.integers(0, P)); M[i][j] = v; M[j][i] = (-v) % P
                A = [[int(x) for x in rng.integers(0, P, n)] for _ in range(p)]
                Fv = np.zeros(g.D, dtype=np.int64); Fv[0] = 1
                for a in A:
                    acc = np.zeros(g.D, dtype=np.int64)
                    for i in range(n):
                        acc = (acc + a[i] * right_mul_gen(g, Fv, i)) % P
                    Fv = acc
                brute = top_of_product(g, Fv, g.exp2(M))
                rnd.append(brute == berezin_pf(A, M, n))
    print('random bordered-Pfaffian checks', sum(rnd), '/', len(rnd), round(time.time() - t0, 1), flush=True)
    # ---- (b) actual 11D externals in Lambda(C^16) (odd theta-coordinates of the aligned frame)
    d = json.load(open('C0006-phi%s.json' % H.SUF))
    terms = [((tuple(S), tuple(m)), c) for S, m, c in d['phi']]
    Km = F.Kmat()
    g = Gr(16)
    E32 = np.eye(32, dtype=np.int64)
    lam = cone_points(1, 8080)[0]
    Psi0 = F.superfield(terms, lam)
    states = {}
    for S in [(), (0,), (1, 4, 7), (2, 5), (0, 1, 2, 3, 4, 5, 6, 7)]:
        X = Psi0.copy()
        for j in reversed(S):
            X = F.apply_q(X, E32[H.FI[j]], Km)
        states[S] = X
    forms = {}
    gf = []
    for S, X in states.items():
        c, ls, M, ok = gauss_form(g, X)
        forms[S] = (c, ls, M)
        gf.append(dict(S=list(S), linear_factors=len(ls), rank_M=int(nmod_mat(M, P).rank()), reconstruction_exact=ok))
        print(gf[-1], round(time.time() - t0, 1), flush=True)
    # products: int d^16 theta  theta^{I} X_S X_T  (with I chosen to make the total parity/degree possible)
    prods = []
    cases = [((), (0,), (3,)), ((), (1, 4, 7), (0, 9)), ((0,), (2, 5), (4,)), ((2, 5), (0, 1, 2, 3, 4, 5, 6, 7), (1, 6)),
             ((), (), ()), ((0,), (1, 4, 7), ()), ((1, 4, 7), (0, 1, 2, 3, 4, 5, 6, 7), (2, 11))]
    for S, T, I in cases:
        # brute force: (theta^I X_S) * X_T, top coefficient
        A_ = np.zeros(g.D, dtype=np.int64); A_[0] = 1
        for i in I:
            A_ = right_mul_gen(g, A_, i)
        Y = A_
        # Y * X_S : expand X_S's linear form representation is not used for brute force: multiply generator-wise
        # use top_of_product on (theta^I X_S) and X_T: need theta^I X_S dense
        Z = states[S].copy()
        for i in reversed(I):
            Z = g.mul_gen(Z, i)
        brute = top_of_product(g, Z, states[T])
        # Pfaffian: theta^I l^S_1.. l^S_r exp(M_S) l^T_1 .. exp(M_T) = theta^I l^S.. l^T.. exp(M_S + M_T)
        rows = [list(E32[0][:0]) for _ in range(0)]
        rows = [[1 if k == i else 0 for k in range(16)] for i in I] + forms[S][1] + forms[T][1]
        Mt = [[(forms[S][2][a][b] + forms[T][2][a][b]) % P for b in range(16)] for a in range(16)]
        pfv = forms[S][0] * forms[T][0] % P * berezin_pf(rows, Mt, 16) % P
        prods.append(dict(S=list(S), T=list(T), insertion=list(I), brute=brute, pfaffian=pfv, agree=(brute == pfv)))
        print(prods[-1], round(time.time() - t0, 1), flush=True)
    # (c) random linear combinations (weight-generic), linearity on the Pfaffian side; parity-consistent insertions
    odd = [S for S in states if len(S) % 2 == 0]      # X_S odd for |S| even
    even = [S for S in states if len(S) % 2 == 1]
    combos = []
    for trial in range(8):
        cA = {S: int(rng.integers(1, P)) for S in odd}
        cB = {S: int(rng.integers(1, P)) for S in (even if trial % 2 == 0 else odd)}
        k = int(rng.integers(0, 4)) * 2 + (0 if trial % 2 == 0 else 1) * 0
        par_needed = (1 + (0 if trial % 2 == 0 else 1)) % 2       # parity of A*B; insertion must make total even
        I = tuple(sorted(rng.choice(16, size=(k + par_needed), replace=False).tolist()))
        Asum = sum(c * states[S] for S, c in cA.items()) % P
        Bsum = sum(c * states[S] for S, c in cB.items()) % P
        Z = Asum.copy()
        for i in reversed(I):
            Z = g.mul_gen(Z, i)
        brute = top_of_product(g, Z, Bsum)
        tot = 0
        for S, ca in cA.items():
            for T, cb in cB.items():
                rows = [[1 if kk == i else 0 for kk in range(16)] for i in I] + forms[S][1] + forms[T][1]
                Mt = [[(forms[S][2][a][b] + forms[T][2][a][b]) % P for b in range(16)] for a in range(16)]
                tot = (tot + ca * cb % P * forms[S][0] % P * forms[T][0] % P * berezin_pf(rows, Mt, 16)) % P
        combos.append(dict(insertion=list(I), brute=brute, pfaffian=tot, agree=(brute == tot), nonzero=(brute != 0)))
        print(combos[-1], round(time.time() - t0, 1), flush=True)
    json.dump(dict(prime=P, random_checks=dict(passed=sum(rnd), total=len(rnd)), gauss_forms=gf, products=prods,
                   combinations=combos),
              open('C0006-pfaff%s.json' % H.SUF, 'w'), indent=1)
