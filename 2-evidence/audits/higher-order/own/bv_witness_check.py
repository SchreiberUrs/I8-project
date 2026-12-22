#!/usr/bin/env python3
"""Independent check (audit-higher-order, own code) of the Jacobi consequences and the formal
two-loop witness of T2-higher-order-witness, in a concrete BV antibracket algebra.

Model: a finite-dimensional BV phase space with commuting and anticommuting fields of ghost
numbers 0 and 1 and their antifields (gh* = -gh-1, parity flipped). Functionals are
supercommutative polynomials with rational coefficients. Antibracket (Henneaux-Teitelboim):
   (F,G) = sum_a [ F d<_{phi^a} d>_{phi*_a} G  -  F d<_{phi*_a} d>_{phi^a} G ].
Conventions as in the paper: s = (S0, .), O = (S1,S2), C = 1/2 (S2,S2).

Part A (universal identities, random S0,S1,S2 of ghost number 0, NOT satisfying the master
relations): with r0 = 1/2(S0,S0), r1 = (S0,S1), r2 = (S0,S2) + 1/2(S1,S1) we check exactly
   1/2(P,P) = r0 + b r1 + b^2 r2 + b^3 O + b^4 C                      (P = S0 + b S1 + b^2 S2)
   (P,(P,P)) = 0
   (S0,O)            = (r1,S2) - (S1,r2)
   (S1,O) + (S0,C)   = (r2,S2)
   (S1,C) + (S2,O)   = 0
   (S2,C)            = 0
so that, when r0 = r1 = r2 = 0, sO = 0, (S1,O) = -sC, (S1,C) = -(S2,O), (S2,C) = 0.
We also check graded symmetry of the bracket on the ghost-0 / ghost-1 elements used.
Part B (a model in which the relations hold and O, C != 0): S0 = 0 [s = 0], S1 with (S1,S1)=0,
S2 arbitrary; then the witness M2 = -b^3 (O + beta C) and the identities are checked.
Part C (a model with s != 0 and all relations holding): S0 = x* c (s x = c), S1, S2 solved by
linear algebra; witness checked order by order.
Part D: the central-line example Z (formal adjoined generator) — see order4_central_line.py.
"""
import itertools, random, sys
from fractions import Fraction as Fr

# ---------------- supercommutative polynomial algebra ----------------
class Alg:
    def __init__(self, fields):
        # fields: list of (name, parity, ghost); antifields are added automatically
        self.vars = []
        for (n, p, g) in fields:
            self.vars.append((n, p, g))
        self.nf = len(self.vars)
        for (n, p, g) in fields:
            self.vars.append((n + '*', 1 - p, -g - 1))
        self.N = len(self.vars)
        self.par = [v[1] for v in self.vars]
        self.gh = [v[2] for v in self.vars]
        self.spin = None

    def mono_mul(self, m1, m2):
        # monomials: tuples of exponents; returns (sign, m) or None
        sign = 1
        for i in range(self.N):
            if self.par[i] and m1[i] and m2[i]:
                return None
        # sign: for each odd var b in m2 and odd var a in m1 with a > b, a must pass b
        odd1 = [i for i in range(self.N) if self.par[i] and m1[i]]
        odd2 = [i for i in range(self.N) if self.par[i] and m2[i]]
        cnt = 0
        for a in odd1:
            for b in odd2:
                if a > b:
                    cnt += 1
        if cnt % 2:
            sign = -1
        return sign, tuple(x + y for x, y in zip(m1, m2))

    def mul(self, F, G):
        H = {}
        for m1, c1 in F.items():
            for m2, c2 in G.items():
                r = self.mono_mul(m1, m2)
                if r is None:
                    continue
                s, m = r
                H[m] = H.get(m, 0) + s * c1 * c2
        return {m: c for m, c in H.items() if c != 0}

    def add(self, *Fs, coeffs=None):
        H = {}
        if coeffs is None:
            coeffs = [1] * len(Fs)
        for F, k in zip(Fs, coeffs):
            for m, c in F.items():
                H[m] = H.get(m, 0) + k * c
        return {m: c for m, c in H.items() if c != 0}

    def scale(self, F, k):
        return {m: k * c for m, c in F.items() if k * c != 0}

    def dleft(self, F, v):
        H = {}
        for m, c in F.items():
            if m[v] == 0:
                continue
            if self.par[v]:
                nodd_before = sum(1 for i in range(v) if self.par[i] and m[i])
                s = -1 if nodd_before % 2 else 1
                mm = list(m); mm[v] = 0
                H[tuple(mm)] = H.get(tuple(mm), 0) + s * c
            else:
                mm = list(m); e = mm[v]; mm[v] -= 1
                H[tuple(mm)] = H.get(tuple(mm), 0) + e * c
        return {m: c for m, c in H.items() if c != 0}

    def dright(self, F, v):
        H = {}
        for m, c in F.items():
            if m[v] == 0:
                continue
            if self.par[v]:
                nodd_after = sum(1 for i in range(v + 1, self.N) if self.par[i] and m[i])
                s = -1 if nodd_after % 2 else 1
                mm = list(m); mm[v] = 0
                H[tuple(mm)] = H.get(tuple(mm), 0) + s * c
            else:
                mm = list(m); e = mm[v]; mm[v] -= 1
                H[tuple(mm)] = H.get(tuple(mm), 0) + e * c
        return {m: c for m, c in H.items() if c != 0}

    def br(self, F, G):
        out = []
        for a in range(self.nf):
            astar = a + self.nf
            out.append(self.mul(self.dright(F, a), self.dleft(G, astar)))
            out.append(self.scale(self.mul(self.dright(F, astar), self.dleft(G, a)), -1))
        return self.add(*out)

    def ghost(self, m):
        return sum(e * g for e, g in zip(m, self.gh))

    def parity(self, m):
        return sum(e * p for e, p in zip(m, self.par)) % 2

    def monomials(self, maxdeg, gh, maxexp=2):
        res = []
        ranges = [range(0, 2) if self.par[i] else range(0, maxexp + 1) for i in range(self.N)]
        for m in itertools.product(*ranges):
            d = sum(m)
            if 1 <= d <= maxdeg and self.ghost(m) == gh and self.parity(m) == (gh % 2):
                res.append(m)
        return res

    def rand(self, monos, k, rng, nz=6):
        F = {}
        for m in rng.sample(monos, min(k, len(monos))):
            c = Fr(rng.randint(-nz, nz), rng.randint(1, 3))
            if c != 0:
                F[m] = c
        return F

    def gh_of(self, F):
        gs = {self.ghost(m) for m in F}
        return gs

    def show(self, F, maxterms=6):
        items = list(F.items())[:maxterms]
        def mstr(m):
            return '*'.join(self.vars[i][0] + ('' if e == 1 else '^%d' % e) for i, e in enumerate(m) if e) or '1'
        return ' + '.join('(%s)%s' % (c, mstr(m)) for m, c in items) + (' + ...' if len(F) > maxterms else '')


def is_zero(F):
    return len(F) == 0


def check(name, cond, results):
    results.append((name, bool(cond)))
    print(('PASS ' if cond else 'FAIL ') + name)


def poly_in_b(A, terms):
    """terms: dict power -> functional ; returns dict power->functional (sum)"""
    return terms


def main():
    rng = random.Random(20261130)
    results = []
    # fields: x,y bosonic gh0 ; psi fermionic gh0 (spinor-like); c odd gh1 (gauge ghost); xi even gh1 (susy-like ghost)
    A = Alg([('x', 0, 0), ('y', 0, 0), ('psi', 1, 0), ('c', 1, 1), ('xi', 0, 1)])
    mon0 = A.monomials(4, 0)
    print('ghost-0 monomials (deg<=4, parity = gh mod 2):', len(mon0))
    # ---------------- Part A: universal identities, several random draws ----------------
    for trial in range(3):
        S0 = A.rand(mon0, 10, rng); S1 = A.rand(mon0, 10, rng); S2 = A.rand(mon0, 10, rng)
        br = A.br
        half = Fr(1, 2)
        r0 = A.scale(br(S0, S0), half)
        r1 = br(S0, S1)
        r2 = A.add(br(S0, S2), A.scale(br(S1, S1), half))
        O = br(S1, S2)
        C = A.scale(br(S2, S2), half)
        # 1/2(P,P) expansion: check coefficientwise with b as formal variable:
        # (P,P) = (S0,S0) + 2b(S0,S1) + b^2[2(S0,S2)+(S1,S1)] + 2b^3(S1,S2) + b^4 (S2,S2)
        # (requires symmetry of the bracket on ghost-0 elements)
        check('A%d graded symmetry (S0,S1)=(S1,S0) on gh0' % trial, is_zero(A.add(br(S0, S1), br(S1, S0), coeffs=[1, -1])), results)
        check('A%d graded symmetry (S1,S2)=(S2,S1) on gh0' % trial, is_zero(A.add(br(S1, S2), br(S2, S1), coeffs=[1, -1])), results)
        check('A%d graded antisymmetry (S2,O)=-(O,S2) [gh0,gh1]' % trial, is_zero(A.add(br(S2, O), br(O, S2))), results)
        check('A%d ghost(O)=1, ghost(C)=1' % trial, A.gh_of(O) <= {1} and A.gh_of(C) <= {1}, results)
        # (P,(P,P)) = 0 coefficientwise: b^k coefficient of sum over i+j+l = k of (S_i,(S_j,S_l))
        S = [S0, S1, S2]
        ok = True
        for k in range(0, 7):
            terms = []
            for i in range(3):
                for j in range(3):
                    l = k - i - j
                    if 0 <= l <= 2:
                        terms.append(br(S[i], br(S[j], S[l])))
            if not is_zero(A.add(*terms)):
                ok = False
                print('   (P,(P,P)) nonzero at b^%d' % k)
        check('A%d (P,(P,P)) = 0 coefficientwise in b (orders 0..6)' % trial, ok, results)
        sO = br(S0, O)
        check('A%d (S0,O) = (r1,S2) - (S1,r2)' % trial, is_zero(A.add(sO, br(r1, S2), br(S1, r2), coeffs=[1, -1, 1])), results)
        sC = br(S0, C)
        check('A%d (S1,O) + (S0,C) = (r2,S2)' % trial, is_zero(A.add(br(S1, O), sC, br(r2, S2), coeffs=[1, 1, -1])), results)
        check('A%d (S1,C) + (S2,O) = 0' % trial, is_zero(A.add(br(S1, C), br(S2, O))), results)
        check('A%d (S2,C) = 0' % trial, is_zero(br(S2, C)), results)
        # sign sensitivity: the alternative sign (S1,O) = +sC must FAIL generically (unless sC=(S1,O)=0)
        alt = A.add(br(S1, O), sC, coeffs=[1, -1])
        check('A%d control: (S1,O) - (S0,C) - (r2,S2) != 0 (wrong sign detected)' % trial,
              not is_zero(A.add(alt, br(r2, S2), coeffs=[1, -1])), results)
        # right-action convention s' = (., S0): s'C = -(S0,C) on ghost-one C
        check('A%d convention: (C,S0) = -(S0,C)' % trial, is_zero(A.add(br(C, S0), sC)), results)
        print('   sizes: |O|=%d |C|=%d |sC|=%d' % (len(O), len(C), len(sC)))
    # ---------------- Part B: s = 0 model with relations satisfied and O,C nonzero ----------------
    S0 = {}
    # S1 = x* c  (gh: -1 + 1 = 0), (S1,S1) = 0 since S1 depends on x* and c only (no x, no c*)
    def mono(**kw):
        m = [0] * A.N
        names = [v[0] for v in A.vars]
        for k, e in kw.items():
            k = k.replace('_s', '*')
            m[names.index(k)] = e
        return tuple(m)
    S1 = {mono(x_s=1, c=1): Fr(1)}
    check('B (S1,S1) = 0', is_zero(A.br(S1, S1)), results)
    S2 = A.rand(mon0, 12, rng)
    O = A.br(S1, S2); C = A.scale(A.br(S2, S2), Fr(1, 2))
    print('   B: O =', A.show(O)); print('   B: C =', A.show(C))
    check('B O != 0 and C != 0', (not is_zero(O)) and (not is_zero(C)), results)
    check('B (S1,O) = 0 (= -sC with s=0)', is_zero(A.br(S1, O)), results)
    check('B (S1,C) = -(S2,O)', is_zero(A.add(A.br(S1, C), A.br(S2, O))), results)
    check('B (S2,C) = 0', is_zero(A.br(S2, C)), results)
    # ---------------- Part C: s != 0, relations solved by linear algebra ----------------
    # S0 = x* c : s = (S0, .) ; (S0,S0)=0.
    S0 = {mono(x_s=1, c=1): Fr(1)}
    check('C (S0,S0) = 0', is_zero(A.br(S0, S0)), results)
    # choose S1 among ghost-0 functionals with sS1 = 0 and (S1,S1) exact: solve linear system
    import sympy as sp
    def solve_closed(monos, target=None):
        """return basis of {F in span(monos): (S0,F) = target}"""
        cols = []
        rows = {}
        for m in monos:
            img = A.br(S0, {m: Fr(1)})
            cols.append(img)
            for mm in img:
                rows.setdefault(mm, len(rows))
        if target:
            for mm in target:
                rows.setdefault(mm, len(rows))
        M = sp.zeros(len(rows), len(monos))
        for j, img in enumerate(cols):
            for mm, c in img.items():
                M[rows[mm], j] = sp.Rational(c.numerator, c.denominator)
        b = sp.zeros(len(rows), 1)
        if target:
            for mm, c in target.items():
                b[rows[mm], 0] = sp.Rational(c.numerator, c.denominator)
        return M, b
    # closed ghost-0 functionals in the span of a modest monomial set
    mon0s = A.monomials(3, 0)
    M, b = solve_closed(mon0s)
    ns = M.nullspace()
    print('   C: dim span =', len(mon0s), ' dim closed =', len(ns))
    # pick S1 = random combination of closed vectors, then solve sS2 = -1/2 (S1,S1)
    found = False
    for attempt in range(40):
        coeffs = [rng.randint(-2, 2) for _ in ns]
        v = sum((c * w for c, w in zip(coeffs, ns)), sp.zeros(len(mon0s), 1))
        S1 = {mon0s[i]: Fr(int(sp.fraction(v[i])[0]), int(sp.fraction(v[i])[1])) for i in range(len(mon0s)) if v[i] != 0}
        if not S1:
            continue
        tgt = A.scale(A.br(S1, S1), Fr(-1, 2))
        if is_zero(tgt):
            continue
        mon2 = A.monomials(5, 0)
        M2, b2 = solve_closed(mon2, tgt)
        try:
            sol, params = M2.gauss_jordan_solve(b2)
        except ValueError:
            continue
        sol = sol.subs({p: rng.randint(-1, 1) for p in params})
        S2 = {}
        for i in range(len(mon2)):
            if sol[i] != 0:
                nmr, dnm = sp.fraction(sp.nsimplify(sol[i]))
                S2[mon2[i]] = Fr(int(nmr), int(dnm))
        O = A.br(S1, S2); C = A.scale(A.br(S2, S2), Fr(1, 2))
        if is_zero(O) or is_zero(C):
            continue
        found = True
        break
    check('C found S1,S2 with sS1=0, sS2=-1/2(S1,S1), O!=0, C!=0', found, results)
    if found:
        print('   C: S1 =', A.show(S1)); print('   C: S2 =', A.show(S2)); print('   C: O =', A.show(O)); print('   C: C =', A.show(C))
        check('C relation sS1 = 0', is_zero(A.br(S0, S1)), results)
        check('C relation sS2 + 1/2(S1,S1) = 0', is_zero(A.add(A.br(S0, S2), A.scale(A.br(S1, S1), Fr(1, 2)))), results)
        check('C sO = 0', is_zero(A.br(S0, O)), results)
        check('C (S1,O) = -sC', is_zero(A.add(A.br(S1, O), A.br(S0, C))), results)
        check('C (S1,O) != 0 (identity non-vacuous)', not is_zero(A.br(S1, O)), results)
        check('C (S1,C) = -(S2,O)', is_zero(A.add(A.br(S1, C), A.br(S2, O))), results)
        check('C (S2,C) = 0', is_zero(A.br(S2, C)), results)
        # witness on the ray: q = beta^3/b^3. 1/2(P,P) + q M2 = sum_k beta^k [...]
        bb = Fr(3, 2)  # a fixed ray constant b
        S = [S0, S1, S2]
        halfPP = {}
        for i in range(3):
            for j in range(3):
                k = i + j
                halfPP.setdefault(k, []).append(A.scale(A.br(S[i], S[j]), Fr(1, 2)))
        halfPP = {k: A.add(*v) for k, v in halfPP.items()}
        # q M2 = (beta^3/b^3)(-b^3)(O + beta C) = -beta^3 O - beta^4 C
        qM2 = {3: A.scale(O, -1), 4: A.scale(C, -1)}
        ok = all(is_zero(A.add(halfPP.get(k, {}), qM2.get(k, {}))) for k in range(0, 7))
        check('C 1/2(P,P) + q M2 = 0 at every order beta^0..beta^6 (b=3/2)', ok, results)
        # (P, M2) = 0: M2 = -b^3 O - b^3 beta C
        M2 = {0: A.scale(O, -bb**3), 1: A.scale(C, -bb**3)}
        ok = True
        for k in range(0, 5):
            terms = [A.br(S[i], M2[k - i]) for i in range(3) if 0 <= k - i <= 1]
            if not is_zero(A.add(*terms)):
                ok = False; print('   (P,M2) nonzero at beta^%d' % k)
        check('C (P, M2) = 0 at every order beta^0..beta^4', ok, results)
    npass = sum(1 for _, r in results if r); n = len(results)
    print('\nSUMMARY: %d/%d checks passed' % (npass, n))
    return 0 if npass == n else 1

if __name__ == '__main__':
    sys.exit(main())
