"""
04_bv_auxiliary_toy.py -- the mechanism behind T2, checked exactly in the smallest model:
an off-shell supersymmetric action that is LINEAR in the deformation parameter beta becomes, after elimination
of the auxiliary field, an on-shell BV action that is an infinite series in beta, whose obstruction cochains
(S_1,S_1), (S_1,S_2), ... are nonzero and exact at every order.

Model (zero-dimensional, two supercharges, same algebra as script 08 of the toy package without derivatives):
   fields x (even), psi_1, psi_2 (odd), auxiliary F (even);  constant commuting ghosts xi_1, xi_2;
   Q_a x = psi_a,   Q_a psi_b = eps_ab F,   Q_a F = 0      (closes off shell).
   S_cl = 1/2 F^2 + F W'(x) + W''(x) psi_1 psi_2  +  beta * S_def ,
   S_def = F^4/4 + F^2 ( F k'(x) + k''(x) psi_1 psi_2 )            [any g(F)(F k' + k'' psi_1 psi_2) is invariant]
   with W = x^3/3, k = x^2/2.
Off-shell BV action:  S_off = S_cl - x* xi^a psi_a + psi*_b xi^a eps_ab F   (linear in antifields, linear in beta;
the relative sign is the left/right-derivation sign, see the comment at the definition).

Steps: (1) check (S_off,S_off) = 0 exactly; (2) solve dS_off/dF = 0 for F as a power series in beta (the
solution contains the antifields, which is how the on-shell algebra becomes open); (3) substitute, expand
S_red = S_0 + beta S_1 + beta^2 S_2 + beta^3 S_3 + ...; (4) check the master equation order by order and print
the obstruction cochains.
All arithmetic exact (rational coefficients, Grassmann variables handled explicitly).
"""
from fractions import Fraction as Fr

EVEN = ['x', 'F', 'ps1', 'ps2', 'xi1', 'xi2', 'b']      # ps_a = psi*_a (even), b = beta
ODD = ['p1', 'p2', 'xs']                                 # psi_1, psi_2, x* (odd)
NE = len(EVEN)
BMAX = 3                                                 # keep powers of beta up to BMAX


class GP:
    """polynomial in even variables times ordered products of odd variables"""
    def __init__(self, d=None):
        self.d = {k: v for k, v in (d or {}).items() if v != 0}

    @staticmethod
    def var(name):
        if name in EVEN:
            e = [0] * NE; e[EVEN.index(name)] = 1
            return GP({(tuple(e), ()): Fr(1)})
        return GP({((0,) * NE, (ODD.index(name),)): Fr(1)})

    @staticmethod
    def const(c):
        return GP({((0,) * NE, ()): Fr(c)})

    def __add__(self, o):
        o = o if isinstance(o, GP) else GP.const(o)
        r = dict(self.d)
        for k, v in o.d.items():
            r[k] = r.get(k, 0) + v
        return GP(r)
    __radd__ = __add__

    def __neg__(self):
        return GP({k: -v for k, v in self.d.items()})

    def __sub__(self, o):
        return self + (-(o if isinstance(o, GP) else GP.const(o)))

    def __mul__(self, o):
        o = o if isinstance(o, GP) else GP.const(o)
        r = {}
        for (e1, o1), v1 in self.d.items():
            for (e2, o2), v2 in o.d.items():
                if set(o1) & set(o2):
                    continue
                e = tuple(a + c for a, c in zip(e1, e2))
                if e[EVEN.index('b')] > BMAX:
                    continue
                merged = list(o1) + list(o2)
                sign = 1
                for i in range(len(merged)):
                    for j in range(i + 1, len(merged)):
                        if merged[i] > merged[j]:
                            sign = -sign
                key = (e, tuple(sorted(merged)))
                r[key] = r.get(key, 0) + sign * v1 * v2
        return GP(r)
    __rmul__ = __mul__

    def __pow__(self, n):
        r = GP.const(1)
        for _ in range(n):
            r = r * self
        return r

    def iszero(self):
        return not self.d

    def diff(self, name, side='l'):
        r = {}
        if name in EVEN:
            i = EVEN.index(name)
            for (e, o), v in self.d.items():
                if e[i]:
                    e2 = list(e); e2[i] -= 1
                    key = (tuple(e2), o)
                    r[key] = r.get(key, 0) + v * e[i]
        else:
            i = ODD.index(name)
            for (e, o), v in self.d.items():
                if i in o:
                    pos = o.index(i)
                    sgn = (-1) ** pos if side == 'l' else (-1) ** (len(o) - 1 - pos)
                    key = (e, o[:pos] + o[pos + 1:])
                    r[key] = r.get(key, 0) + sgn * v
        return GP(r)

    def subs_even(self, name, val):
        """substitute the even variable `name` by the (even) element val"""
        i = EVEN.index(name)
        r = GP()
        powers = {0: GP.const(1)}
        for (e, o), v in self.d.items():
            n = e[i]
            if n not in powers:
                m = max(powers)
                while m < n:
                    powers[m + 1] = powers[m] * val; m += 1
            e2 = list(e); e2[i] = 0
            r = r + GP({(tuple(e2), o): v}) * powers[n]
        return r

    def beta_coeff(self, n):
        i = EVEN.index('b')
        out = {}
        for (e, o), v in self.d.items():
            if e[i] == n:
                e2 = list(e); e2[i] = 0
                out[(tuple(e2), o)] = v
        return GP(out)

    def __str__(self):
        if not self.d:
            return "0"
        names_o = {0: 'psi1', 1: 'psi2', 2: 'x*'}
        names_e = ['x', 'F', 'psi1*', 'psi2*', 'xi1', 'xi2', 'beta']
        terms = []
        for (e, o), v in sorted(self.d.items()):
            mon = "*".join(["%s^%d" % (names_e[i], p) if p > 1 else names_e[i] for i, p in enumerate(e) if p] + [names_o[i] for i in o])
            terms.append("%s%s" % (("%+d" % v) if v.denominator == 1 else ("%+d/%d" % (v.numerator, v.denominator)), ("*" + mon) if mon else ""))
        return " ".join(terms)


PAIRS = [('x', 'xs'), ('p1', 'ps1'), ('p2', 'ps2')]       # (field, antifield)


def bracket(A, B):
    r = GP()
    for f, a in PAIRS:
        r = r + A.diff(f, 'r') * B.diff(a, 'l') - A.diff(a, 'r') * B.diff(f, 'l')
    return r


x, F, ps1, ps2, xi1, xi2, b = [GP.var(n) for n in EVEN]
p1, p2, xs = [GP.var(n) for n in ODD]
Wp, Wpp = x * x, 2 * x                    # W = x^3/3
kp, kpp = x, GP.const(1)                  # k = x^2/2

S_def = Fr(1, 4) * F ** 4 + F * F * (F * kp + kpp * p1 * p2)
S_cl = Fr(1, 2) * F * F + F * Wp + Wpp * p1 * p2 + b * S_def
# antifield terms: x* xi^a psi_a + psi*_b xi^a eps_ab F  with eps_12 = +1:  Q_1 psi_2 = F, Q_2 psi_1 = -F
J = ps2 * xi1 - ps1 * xi2                 # coefficient of F in the antifield term
# The antibracket generates the RIGHT action A -> (A,S).  The right derivation belonging to the odd left derivation
# xi^a Q_a acts on even generators with the opposite sign and on odd generators with the same sign, hence the
# relative minus sign between the two antifield terms.
S_off = S_cl - xs * (xi1 * p1 + xi2 * p2) + J * F

if __name__ == "__main__":
    ok = True

    def show(A):
        return "0" if A.iszero() else "NONZERO (%d monomials)" % len(A.d)

    def reduce_F(S_offshell):
        """solve dS/dF = 0 for F as a series in beta and substitute"""
        dS = S_offshell.diff('F')
        Fsol = -(Wp + J)
        for _ in range(BMAX + 1):
            # dS = F + W' + J + beta*(...)  =>  F = -(W'+J) - [dS - F - W' - J](F)
            Fsol = -(Wp + J) - (dS - F - Wp - J).subs_even('F', Fsol)
        return Fsol, dS.subs_even('F', Fsol), S_offshell.subs_even('F', Fsol)

    # (1) off-shell master equation.  F is inert (Q F = 0) and has no antifield: it is a spectator in the bracket.
    m_off = bracket(S_off, S_off)
    print("(1) off shell:  (S_off, S_off) = %s      [S_off is linear in beta and linear in antifields]" % show(m_off))
    ok = ok and m_off.iszero()
    inv0 = bracket(S_off.beta_coeff(0), S_off.beta_coeff(0))
    inv1 = bracket(S_off.beta_coeff(0), S_off.beta_coeff(1))
    self1 = bracket(S_off.beta_coeff(1), S_off.beta_coeff(1))
    print("    order by order:  (S_off,0 , S_off,0) = %s,   (S_off,0 , S_def) = %s,   (S_def, S_def) = %s" % (show(inv0), show(inv1), show(self1)))
    ok = ok and inv0.iszero() and inv1.iszero() and self1.iszero()

    # (2) eliminate F
    Fsol, resid, S_red = reduce_F(S_off)
    print("\n(2) auxiliary field:  F = F_0 + beta F_1 + ...,   F_0 = -(W' + J),   J = xi_1 psi2* - xi_2 psi1*")
    print("    dS_off/dF at the solution, through beta^%d: %s" % (BMAX, show(resid)))
    print("    number of monomials in F_0, F_1, F_2, F_3: %s" % ", ".join(str(len(Fsol.beta_coeff(n).d)) for n in range(BMAX + 1)))
    ok = ok and resid.iszero()

    # (3) reduced (on-shell) BV action
    S = [S_red.beta_coeff(n) for n in range(BMAX + 1)]
    print("\n(3) on-shell BV action  S_red = S_0 + beta S_1 + beta^2 S_2 + beta^3 S_3 + O(beta^4)")
    print("    S_0 =", S[0])
    print("    number of monomials in S_1, S_2, S_3: %d, %d, %d   (the series does not terminate)" % (len(S[1].d), len(S[2].d), len(S[3].d)))
    iq = (EVEN.index('ps1'), EVEN.index('ps2'))
    quad = any(e[iq[0]] + e[iq[1]] >= 2 for (e, o) in S[0].d)
    print("    S_0 contains terms quadratic in antifields (the on-shell algebra is open):", quad)
    ok = ok and quad and not S[2].iszero() and not S[3].iszero()

    # (4) master equation order by order
    print("\n(4) master equation of the on-shell theory, order by order:")
    full = bracket(S_red, S_red)
    for n in range(BMAX + 1):
        c = full.beta_coeff(n)
        ok = ok and c.iszero()
        print("    beta^%d coefficient of (S_red, S_red): %s" % (n, show(c)))
    s = lambda A: bracket(S[0], A)
    O11 = bracket(S[1], S[1])
    O12 = bracket(S[1], S[2])
    print("    s S_1 = (S_0, S_1) = %s" % show(s(S[1])))
    print("    (S_1, S_1) = %s;    (S_1, S_1) + 2 s S_2 = %s" % (show(O11), show(O11 + 2 * s(S[2]))))
    print("    O := (S_1, S_2) = %s;    O + s S_3 = %s" % (show(O12), show(O12 + s(S[3]))))
    ok = ok and s(S[1]).iszero() and (O11 + 2 * s(S[2])).iszero() and (O12 + s(S[3])).iszero()
    ok = ok and not O11.iszero() and not O12.iszero()
    lowest = sorted(O12.d.items(), key=lambda kv: (sum(kv[0][0]), kv[0]))[:4]
    print("    four lowest-degree terms of O:", GP(dict(lowest)))

    # (5) branch ambiguity: add a second, independent off-shell invariant at order beta^2
    #     S_off' = S_off + beta^2 c F^6/6.  On shell this changes S_2 by a closed H_2 and O by (S_1, H_2).
    c = Fr(7, 3)
    S_off2 = S_off + b * b * c * Fr(1, 6) * F ** 6
    _, resid2, S_red2 = reduce_F(S_off2)
    T = [S_red2.beta_coeff(n) for n in range(BMAX + 1)]
    H2 = T[2] - S[2]
    dO = bracket(S[1], H2)
    print("\n(5) branch ambiguity.  S_off' = S_off + beta^2 (7/3) F^6/6  (a second off-shell invariant):")
    print("    (S_off', S_off') = %s;   auxiliary equation residual: %s" % (show(bracket(S_off2, S_off2)), show(resid2)))
    print("    H_2 := S_2' - S_2 = %s;   s H_2 = %s;   S_1' - S_1 = %s" % (show(H2), show(s(H2)), show(T[1] - S[1])))
    print("    change of the obstruction cochain (S_1, H_2) = %s;   (S_1, H_2) + s (S_3' - S_3) = %s" % (show(dO), show(dO + s(T[3] - S[3]))))
    ok = ok and bracket(S_off2, S_off2).iszero() and resid2.iszero() and s(H2).iszero() and not H2.iszero()
    ok = ok and (T[1] - S[1]).iszero() and not dO.iszero() and (dO + s(T[3] - S[3])).iszero()

    print("""
Reading.  Off shell the deformation stops at first order and nothing can be obstructed.  On shell the same theory
has S_2, S_3, ... all nonzero; the cochains (S_1,S_1) and O = (S_1,S_2) are nonzero; and each is exact, with the
primitive supplied by the elimination of the auxiliary field.  A different choice of S_2 changes the cochain O by
(S_1,H_2) with s H_2 = 0; for H_2 born from an off-shell invariant the changed cochain is again exact (5).
This is the structure claimed for five-dimensional minimal supergravity with the Weyl-squared invariant in
REPORT-5d, T2.  The toy says nothing about an H_2 that has no off-shell origin.""")
    print("ALL CHECKS PASSED" if ok else "SOME CHECK FAILED")
