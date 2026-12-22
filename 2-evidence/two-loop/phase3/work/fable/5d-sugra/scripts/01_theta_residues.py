"""
01_theta_residues.py -- overall ultraviolet residues of the two-loop theta/sunset skeleton in D dimensions,
in the normalization of paper 3 (sections 5.3 and 5.5), and the D = 5 tables.

Definition.  For positive integers with a + b + c = D (logarithmic overall divergence),

    int d^dk d^dl / pi^d  1/((k^2)^a (l^2)^b ((k+l)^2)^c)  =  rho_D(a,b,c)/eps + finite,     d = D - 2 eps,

(infrared regulated).  Doing the inner loop first gives the closed form

    R_D(a,b,c) = G(D/2-a) G(D/2-b) G(D/2-c) / ( G(D/2) G(a) G(b) G(c) ),        rho_D = R_D / 2

(G = Gamma).  R_D vanishes when an index is <= 0 (the graph factorizes into one-loop integrals, which have no
pole in odd dimension).  In the measure d^dk/(2 pi)^d per loop the pole is rho_D/((4 pi)^D eps).

Checks printed:
 (a) the closed form against direct numerical integration of the projective Schwinger integral
        R_D = 1/(G(a)G(b)G(c)) * int_0^oo int_0^oo dalpha dbeta alpha^(a-1) beta^(b-1) (alpha beta+alpha+beta)^(-D/2)
     for index sets without subdivergence;
 (b) the number quoted in paper 3, Theorem 5.8: "the marked (4,4,4) read at D = 11 is pi/124740":
        (2/D) rho_D(a-1,b,c) at D = 11, (a,b,c) = (4,4,4);
 (c) the marker identity of Theorem 5.8, item 3, for a+b+c = D+1:
        b R_{D+2}(a,b+1,c) + c R_{D+2}(a,b,c+1) = (2/D) R_D(a-1,b,c),
     on all 2,600 ordered triples at odd D = 3..31 (the audit's set) and all 27,965 through D = 69;
 (d) D = 3: rho_3(1,1,1)/(4 pi)^3 = 1/(64 pi^2), the sunset pole used in REPORT-toy-model;
 (e) the D = 5 tables, including numerators (index shifts) and the Gram numerator G_2(k,l).
"""
import sympy as sp
import mpmath as mp
from fractions import Fraction
from math import factorial


def _gamma_half(n2):
    """Gamma(n2/2)/sqrt(pi) for odd n2 (any sign), as a Fraction."""
    assert n2 % 2
    val, m = Fraction(1), 1            # Gamma(1/2) = sqrt(pi)
    while m < n2:                      # Gamma(x+1) = x Gamma(x)
        val *= Fraction(m, 2); m += 2
    while m > n2:
        m -= 2; val /= Fraction(m, 2)
    return val


def R_over_pi(D, a, b, c):
    """R_D(a,b,c)/pi as an exact Fraction (D odd, a+b+c = D)."""
    assert a + b + c == D and D % 2
    if a <= 0 or b <= 0 or c <= 0:
        return Fraction(0)
    num = _gamma_half(D - 2 * a) * _gamma_half(D - 2 * b) * _gamma_half(D - 2 * c)
    return num / (_gamma_half(D) * factorial(a - 1) * factorial(b - 1) * factorial(c - 1))

x, y, z = sp.symbols('x y z')


def R(D, a, b, c):
    """R_D(a,b,c) for integers a,b,c (any sign) with a+b+c = D, D odd.  Exact (rational multiple of pi)."""
    f = R_over_pi(D, a, b, c)
    return sp.Rational(f.numerator, f.denominator) * sp.pi


def rho(D, a, b, c):
    return R(D, a, b, c) / 2


def rho_poly(D, numer, a, b, c):
    """pole coefficient of  numer(x,y,z)/(x^a y^b z^c)  with x=k^2, y=l^2, z=(k+l)^2 (index shifting)."""
    P = sp.Poly(sp.expand(numer), x, y, z)
    tot = 0
    for (i, j, k_), coef in P.terms():
        assert (a - i) + (b - j) + (c - k_) == D, "not logarithmic: %s" % ((i, j, k_),)
        tot += coef * rho(D, a - i, b - j, c - k_)
    return sp.simplify(tot)


G2 = sp.Rational(1, 2) * (x * y + y * z + z * x) - sp.Rational(1, 4) * (x ** 2 + y ** 2 + z ** 2)   # k^2 l^2 - (k.l)^2

if __name__ == "__main__":
    ok = True
    # (a) numerical check
    print("(a) closed form vs numerical projective integral (index sets with all indices < D/2):")
    mp.mp.dps = 20
    for D, (a, b, c) in ((5, (2, 2, 1)), (7, (3, 2, 2)), (11, (3, 4, 4)), (11, (5, 3, 3)), (11, (5, 5, 1)), (11, (5, 4, 2))):
        f = lambda al, be: al ** (a - 1) * be ** (b - 1) * (al * be + al + be) ** (-mp.mpf(D) / 2)
        num = mp.quad(f, [0, 1, mp.inf], [0, 1, mp.inf]) / (mp.gamma(a) * mp.gamma(b) * mp.gamma(c))
        exact = R(D, a, b, c)
        good = abs(num - mp.mpf(sp.N(exact, 25))) < mp.mpf(10) ** (-8)
        ok = ok and good
        print("    D=%2d (%d,%d,%d):  R = %-14s = %.12f   numerical %.12f   %s" % (D, a, b, c, exact, float(exact), float(num), "PASS" if good else "FAIL"))

    # (b) the quoted 11D number
    val = sp.Rational(2, 11) * rho(11, 3, 4, 4)
    good = sp.simplify(val - sp.pi / 124740) == 0
    ok = ok and good
    print("\n(b) marked (4,4,4) read at D = 11:  (2/11) rho_11(3,4,4) = %s   (paper 3: pi/124740)  %s" % (val, "PASS" if good else "FAIL"))

    # (c) marker identity
    def check_identity(Dmax):
        n, bad = 0, 0
        for D in range(3, Dmax + 1, 2):
            for a in range(1, D):
                for b in range(1, D + 1 - a):
                    c = D + 1 - a - b
                    if c < 1:
                        continue
                    n += 1
                    lhs = b * R_over_pi(D + 2, a, b + 1, c) + c * R_over_pi(D + 2, a, b, c + 1)
                    rhs = Fraction(2, D) * R_over_pi(D, a - 1, b, c)
                    bad += (lhs != rhs)
        return n, bad
    print("\n(c) marker identity b R_{D+2}(a,b+1,c) + c R_{D+2}(a,b,c+1) = (2/D) R_D(a-1,b,c):")
    for Dmax, quoted in ((31, 2600), (69, 27965)):
        n, bad = check_identity(Dmax)
        good = (bad == 0 and n == quoted)
        ok = ok and good
        print("    odd D = 3..%d: %d ordered triples, %d failures   %s" % (Dmax, n, bad, "PASS" if good else "FAIL"))

    # (d) toy normalisation
    val = rho(3, 1, 1, 1) / (4 * sp.pi) ** 3
    good = sp.simplify(val - 1 / (64 * sp.pi ** 2)) == 0
    ok = ok and good
    print("\n(d) D = 3: rho_3(1,1,1)/(4 pi)^3 = %s   (toy report: sunset pole 1/(64 pi^2 eps))  %s" % (val, "PASS" if good else "FAIL"))

    # (e) D = 5 tables
    print("\n(e) D = 5")
    print("    scalar residues rho_5(a,b,c), a+b+c = 5 (pole coefficient per 1/eps, measure d^dk/pi^(d/2) per loop):")
    for t in ((3, 1, 1), (2, 2, 1)):
        print("       %s : %s" % (t, rho(5, *t)))
    print("    in the measure d^dk/(2 pi)^d: divide by (4 pi)^5 = %s" % ((4 * sp.pi) ** 5))
    print("    dimension-shifted residues R_7(a,b,c), a+b+c = 7, entering the marker identity at D = 5:")
    for t in ((5, 1, 1), (4, 2, 1), (3, 3, 1), (3, 2, 2)):
        print("       %s : R_7 = %s" % (t, R(7, *t)))
    print("    marked reads (2/5) rho_5(a-1,b,c) for a+b+c = 6:")
    for t in sorted({(a, b, 6 - a - b) for a in range(1, 5) for b in range(1, 6 - a) if 6 - a - b >= 1}):
        print("       %s : %s" % (t, sp.Rational(2, 5) * rho(5, t[0] - 1, t[1], t[2])))
    print("    numerators by index shifting, e.g.  (k.l)^2/(x^3 y^3 z):  rho_5 = %s"
          % rho_poly(5, ((z - x - y) / 2) ** 2, 3, 3, 1))
    print("    Gram numerator G_2(k,l) = k^2 l^2 - (k.l)^2 over x^a y^b z^c with a+b+c = 7:")
    gram = {}
    for t in sorted({tuple(sorted((a, b, 7 - a - b), reverse=True)) for a in range(1, 6) for b in range(1, 7 - a) if 7 - a - b >= 1}):
        gram[t] = rho_poly(5, G2, *t)
        print("       %s : rho_5[G_2/(x^a y^b z^c)] = %s" % (t, gram[t]))
    print("    same for D = 3 (a+b+c = 5) and D = 11 (a+b+c = 13), symmetric index sets:")
    for D, t in ((3, (2, 2, 1)), (11, (5, 4, 4))):
        print("       D=%2d %s : %s" % (D, t, rho_poly(D, G2, *t)))
    print("\nALL CHECKS PASSED" if ok else "\nSOME CHECK FAILED")
