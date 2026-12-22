"""
04_modelA_projected.py -- Model A in a 't Hooft-Veltman / Breitenlohner-Maison type "projected-interaction"
continuation (scheme H), the three-dimensional analogue of treating the odd-dimensional volume element
Gamma_* like gamma_5:

  * d > 3; bosonic fields, their kinetic terms and couplings are d-dimensional (so D_s = d);
  * Clifford algebra d-dimensional; Gamma_* (the volume element of the physical 3-plane) commutes with the
    3-plane gammas gbar_mu and anticommutes with the evanescent ones ghat_mu; a physical two-component spinor
    is P_+ Psi, P_+ = (1+Gamma_*)/2;
  * fermion kinetic terms are d-dimensional, all fermion INTERACTION vertices (gauge and Yukawa, hence also the
    background mass term) are projected: gbar_mu P_+ and P_+.

Consequences used below (derived in REPORT, App. C):
  - between projected vertices only the P_+ block of the propagator enters; for the massive pair (chi1, lambda)
        S_++(k) = ( -i kbar-slash k^2 + M sigma_x kbar^2 ) / ( k^4 + M^2 kbar^2 ),     kbar^2 = k^2 - khat^2,
    and -i kbar-slash/k^2 for the massless chi2;  the Dirac algebra of the numerators is the honest 3D one in
    the barred momenta.
  - V_2[H] - V_2[DRED] = (terms proportional to D_s - 3) + (terms with at least one evanescent invariant
    khat.khat, lhat.lhat, khat.lhat).  After averaging over the evanescent directions both are (d-3) x (single
    scale two-loop integrals), so only their overall UV POLE contributes as eps -> 0.
  - UV-pole extraction: expand the integrand to total order M^2 at large momenta; the pole is
        (1/(16 pi^2)) (1/(4 eps)) x [coefficient of M^2/(x y z)]
    (in three dimensions (1,1,1) is the only logarithmically divergent sunset monomial with a pole).

The script (i) validates the pole-extraction rule against the full reduction of 02_modelA_sqed3.py, diagram by
diagram, (ii) validates the evanescent averaging formulas, (iii) computes V_2 in scheme H.
"""
import itertools
import sympy as sp
from engine import d, x, y, z, Den, reduce_vacuum, sunset_coefficient_sum
import importlib
modA = importlib.import_module("02_modelA_sqed3")

e, M, a = modA.e, modA.M, modA.a
xi = a ** 2
t = sp.Symbol('t', positive=True)
hx, hy, hc = sp.symbols('hx hy hc')          # khat^2, lhat^2, khat.lhat
n = d - 3                                     # dimension of the evanescent space
c = (z - x - y) / 2
KQ = (y - x - z) / 2
LQ = (x - y - z) / 2


# ------------------------------------------------------------------------------------------------
# averaging over evanescent directions (exact in d):  <prod (vhat_a . vhat_b)>  for vacuum integrands
# ------------------------------------------------------------------------------------------------
def pairings(items):
    if not items:
        yield []
        return
    first = items[0]
    for i in range(1, len(items)):
        rest = items[1:i] + items[i + 1:]
        for p in pairings(rest):
            yield [(first, items[i])] + p


def loops(p1, p2, m):
    """number of closed index loops when the pairings p1 and p2 of 2m slots are superposed"""
    nb = {i: [] for i in range(2 * m)}
    for (i, j) in p1 + p2:
        nb[i].append(j); nb[j].append(i)
    seen, cnt = set(), 0
    for s in range(2 * m):
        if s in seen:
            continue
        cnt += 1
        stack = [s]
        while stack:
            u = stack.pop()
            if u in seen:
                continue
            seen.add(u)
            stack.extend(nb[u])
    return cnt


_avg_cache = {}


def avg(i, j, m, n=n):
    """< (khat^2)^i (lhat^2)^j (khat.lhat)^m > as a polynomial in x=k^2, y=l^2, c=k.l (exact in d).
    n = dimension of the subspace onto which the vectors are projected (default d-3)."""
    key = (i, j, m, n)
    if key in _avg_cache:
        return _avg_cache[key]
    r = i + j + m
    if r == 0:
        return sp.Integer(1)
    vecs = ['k', 'k'] * i + ['l', 'l'] * j + ['k', 'l'] * m
    slots = list(range(2 * r))
    P = list(pairings(slots))
    sp_ = {('k', 'k'): x, ('l', 'l'): y, ('k', 'l'): (z - x - y) / 2, ('l', 'k'): (z - x - y) / 2}
    # T^{mu_1...mu_2r} = sum_pi c_pi g_pi ;  contracting with every pairing sigma:  sum_pi G[sigma,pi] c_pi = S_sigma,
    # G[sigma,pi] = d^loops(sigma,pi).  The projected contraction is  sum_pi c_pi n^loops(target,pi) = w . S,
    # with  G w = (n^loops(target,pi))_pi   (G is symmetric); solved exactly over the field Q(d).
    from sympy.polys.matrices import DomainMatrix
    target = [(2 * s, 2 * s + 1) for s in range(r)]
    G = sp.Matrix(len(P), len(P), lambda A_, B_: d ** loops(P[A_], P[B_], r))
    rhs = sp.Matrix([n ** loops(target, p, r) for p in P])
    dG = DomainMatrix.from_Matrix(G).convert_to(sp.QQ.frac_field(d))
    dr = DomainMatrix.from_Matrix(rhs).convert_to(sp.QQ.frac_field(d))
    w = dG.lu_solve(dr).to_Matrix()
    S = [sp.Mul(*[sp_[(vecs[u], vecs[v_])] for (u, v_) in p]) for p in P]
    res = sum(sp.factor(w[A_]) * S[A_] for A_ in range(len(P)))
    res = sp.factor(sp.together(sp.expand(res)))
    _avg_cache[key] = res
    return res


def average_hats(expr):
    expr = sp.expand(expr)
    P = sp.Poly(expr, hx, hy, hc)
    out = 0
    for (i, j, m), coef in P.terms():
        out += coef * avg(i, j, m)
    return out


def pole_coefficient(integrand):
    """coefficient of M^2/(x y z) in the large-momentum expansion: integrand given as a rational function of
    x,y,z (and hx,hy,hc) with all masses written through M.  Returns the coefficient (function of d, a, e)."""
    m2 = sp.Symbol('m2')
    f = integrand.subs(M, sp.sqrt(m2))
    assert not f.has(sp.sqrt(m2)), "integrand must depend on M only through M^2"
    c2 = sp.diff(f, m2).subs(m2, 0) * M ** 2          # O(M^2) term of the large-momentum expansion
    c2 = sp.expand(sp.together(c2))
    c2 = average_hats(c2)
    N = 12
    num, den = sp.fraction(sp.cancel(sp.together(c2 * (x * y * z) ** N)))
    assert not den.has(x, y, z), den
    P = sp.Poly(sp.expand(num), x, y, z)
    return sp.factor(P.coeff_monomial(x ** (N - 1) * y ** (N - 1) * z ** (N - 1)) / den / M ** 2)


def to_rational(expr):
    return expr.replace(Den, lambda v, msq: 1 / (v + msq))


if __name__ == "__main__":
    print("=" * 100)
    print("Model A in the projected-interaction (HV/BM-type) continuation, scheme H")
    print("=" * 100)

    # (i) validate the pole-extraction rule on the CDR diagrams
    print("\n(i) pole-extraction rule vs full reduction (CDR integrands, D_s symbolic):")
    Ds = modA.Ds
    Dg = modA.diagrams()
    okay = True
    for name, integrand in Dg.items():
        full = sunset_coefficient_sum(reduce_vacuum(integrand)) if reduce_vacuum(integrand).has(sp.Function('I')) else 0
        rule = pole_coefficient(to_rational(integrand)) * M ** 2
        same = sp.simplify(full - rule) == 0
        okay = okay and same
        print("   %-26s sum of sunset coefficients = %-28s rule: %-28s %s" % (name, sp.factor(full), sp.factor(rule), "OK" if same else "MISMATCH"))
    print("   ->", "PASS" if okay else "FAIL")

    # (ii) averaging formulas
    print("\n(ii) evanescent averages (n = d-3):")
    print("   <khat^2>          =", avg(1, 0, 0), "   [= n x/d]")
    print("   <khat.lhat>       =", avg(0, 0, 1), "   [= n k.l/d]")
    print("   <khat^2 lhat^2>   =", sp.factor(avg(1, 1, 0).subs(z, x + y + 2 * sp.Symbol('c'))))
    print("   <(khat^2)^2>      =", avg(2, 0, 0), "   [= n(n+2) x^2/(d(d+2))]")
    chk = sp.simplify(avg(2, 0, 0) - n * (n + 2) * x ** 2 / (d * (d + 2))) == 0 and sp.simplify(avg(1, 0, 0) - n * x / d) == 0
    # consistency: at n = d (no projection) averages reduce to the unprojected invariants
    print("   closed forms for <khat^2>, <(khat^2)^2>:", "PASS" if chk else "FAIL")
    # projecting onto the full d-dimensional space (n -> d) must give back the unprojected monomial,
    # projecting onto a 0-dimensional space must give zero: checks the pairing machinery up to rank 6
    okp = True
    for (i, j, m) in [(1, 0, 0), (0, 0, 1), (1, 1, 0), (0, 0, 2), (2, 0, 1), (1, 1, 1), (0, 1, 2), (0, 0, 3)]:
        full = sp.simplify(avg(i, j, m, n=d) - x ** i * y ** j * c ** m) == 0
        zero = sp.simplify(avg(i, j, m, n=sp.Integer(0))) == 0
        okp = okp and full and zero
    print("   n -> d reproduces the unprojected invariants and n -> 0 gives 0 (ranks 2,4,6):", "PASS" if okp else "FAIL")

    # (iii) scheme H
    print("\n(iii) scheme H: fermion diagrams with projected vertices")
    xb, yb, zb = x - hx, y - hy, z - (hx + hy + 2 * hc)
    klb = c - hc
    kqb = KQ + hx + hc
    lqb = LQ + hy + hc
    a_k = x / (x ** 2 + M ** 2 * xb); a_l = y / (y ** 2 + M ** 2 * yb)
    b_k = xb / (x ** 2 + M ** 2 * xb); b_l = yb / (y ** 2 + M ** 2 * yb)
    trT = 2 * ((zb / z - 1) * klb - 2 * kqb * lqb / z)
    trL = 2 * (2 * kqb * lqb - zb * klb) / z
    cH = -sp.Rational(1, 2) * e ** 2 * (trT / (z + M ** 2) + xi * trL / (z + xi * M ** 2)) * a_k / y
    dH = e ** 2 * (klb * a_k * a_l + M ** 2 * b_k * b_l) / z
    eH = e ** 2 * klb * a_k / (y * (z + xi * M ** 2))
    ferm = {'c: A-chi1-chi2 sunset': cH, 'd: h-lambda-chi1 sunset': dH, 'e: G-lambda-chi2 sunset': eH}
    tot = 0
    print("   pole coefficients P (the UV pole of each diagram is e^2 M^2 P /(64 pi^2 eps)):")
    for name, integrand in Dg.items():
        if name in ferm:
            # sanity: with all hats switched off the scheme-H integrand has the DRED pole
            p0 = pole_coefficient(ferm[name].subs({hx: 0, hy: 0, hc: 0}))
            pD = pole_coefficient(to_rational(integrand.subs(Ds, 3)))
            assert sp.simplify(p0 - pD) == 0, name
            p = pole_coefficient(ferm[name])
            kind = "projected fermions"
        else:
            p = pole_coefficient(to_rational(integrand.subs(Ds, d)))
            kind = "bosonic, D_s = d"
        p = sp.factor(sp.simplify(p / e ** 2))
        tot += p
        print("   %-26s P = %-60s [%s]" % (name, p, kind))
    tot = sp.factor(sp.simplify(tot))
    print("\n   total pole coefficient  P_H(d) =", tot)
    assert tot.subs(d, 3) == 0
    p1 = sp.simplify(sp.diff(tot, d).subs(d, 3))
    print("   P_H(3) = 0 ;  dP_H/dd at d=3 =", p1)
    val = sp.nsimplify(-2 * p1 / 4)
    print("   V_2[H] = e^2 M^2 P_H(d) /(64 pi^2 eps) -> (-2 eps)(%s)/(4 eps) /(16 pi^2) * e^2 M^2" % p1)
    print("          = (%s) * e^4 v^2/(16 pi^2) = (%s) * e^4 |phi|^2/(16 pi^2)     (gauge-parameter independent: %s)"
          % (val, 2 * val, "yes" if not val.has(a) else "NO"))
    print("\n   compare:  CDR  V_2 = (1/2) e^4 v^2/(16 pi^2);   DRED  V_2 = 0.")
