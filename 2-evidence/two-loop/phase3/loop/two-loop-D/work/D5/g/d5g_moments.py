"""
Track D, INSTR-D-0005 (D5.2; extends d4_moments.py by one explicit strict H' coordinate y = e3 component). Schwinger-Wishart moment maps (audit-corrected plane definition) for numerator polynomials
in (u1, u2, x11, x12, x21, x22, c11, c12, c22):  u_i = l_i.k (k in H, exact), x = explicit components along e1, e2,
c = Gram of the spectator components along e3..e10.  The transverse part is centred Gaussian with covariance K (2x2)
after the Schwinger shift (k has no transverse part), so each scheme is a linear map  monomial -> polynomial in the
D-dimensional transverse Gram s (D-1 = 10 - 2 eps), fixed by matching moment polynomials in K:
  plane N=2  : W = span(e1,e2): O(2) average of the x-part (exact) -> h(b); b ~ Wishart_nu, nu = 2 - 2eps; H' = spectators
               (exact Wishart_8); find g with E_{W_{D-1}}[g(s)] = E[h(b)] E[c-part].
  plane N=10 : W = span(e1..e10): O(10) average of (x-part)(c-part) -> h10(b) (exact, n = 10); b ~ Wishart_nu, nu = 10-2eps = D-1.
  ambient    : all transverse components exact (Gaussian in 10 dims), scalar measure in D:  E_{W_{D-1}}[g] = E_exact[f].
  regmut     : plane N=2 with the W-block at nu' = 2 - eps (measure still D): breaks l.l = l^2 at O(eps) (regulator mutation).
Wishart moments E_{W_n(K)}[s11^i s12^j s22^l] are polynomials in n (generating function det(1-2TK)^(-n/2)), computed with sympy.
"""
import sympy as sp
from fractions import Fraction as Fr
from functools import lru_cache
from math import factorial, comb
import itertools
n_, K11, K12, K22, t1, t2, t3 = sp.symbols('n K11 K12 K22 t1 t2 t3')
MAXD = 4
def _wishart_table():
    A = 2*(t1*K11 + t2*K12 + t3*K22) - 4*(t1*t3 - t2**2/4)*(K11*K22 - K12**2)
    # G = (1 - A)^(-n/2) = sum_m (n/2)_m / m! A^m ; A has t-degree >= 1
    G = 0
    for m in range(MAXD + 1):
        G += sp.rf(n_/2, m)/sp.factorial(m)*A**m
    G = sp.expand(G)
    P = sp.Poly(G, t1, t2, t3)
    tab = {}
    for (i, j, l), c in P.terms():
        if i + j + l <= MAXD:
            tab[(i, j, l)] = sp.Poly(sp.expand(c*sp.factorial(i)*sp.factorial(j)*sp.factorial(l)), n_, K11, K12, K22)
    return tab
WT = _wishart_table()
def kmon(d): return [(a, b, d - a - b) for a in range(d + 1) for b in range(d + 1 - a)]       # K11^a K12^b K22^c
def smon(d): return [(i, j, d - i - j) for i in range(d + 1) for j in range(d + 1 - i)]       # s11^i s12^j s22^l
@lru_cache(maxsize=None)
def wishart_vec(beta, nval):
    """E_{W_n}[s^beta] as dict K-monomial -> Fraction, at n = nval (Fraction)"""
    if beta == (0, 0, 0): return {(0, 0, 0): Fr(1)}
    P = WT[beta]; out = {}
    for (e_n, a, b, c), co in P.terms():
        v = Fr(int(sp.numer(co)), int(sp.denom(co))) * (nval**e_n if e_n else 1)
        out[(a, b, c)] = out.get((a, b, c), 0) + v
    return {k: v for k, v in out.items() if v}
from d4_series import S as Ser, gauss_solve
def match(rhs, d, nval):
    """find g (dict s-monomial -> field element) with E_{W_n}[g] = rhs (dict K-monomial -> field element)"""
    Sm = smon(d); Km = kmon(d)
    A = [[wishart_vec(beta, nval).get(km, 0) for beta in Sm] for km in Km]
    g = gauss_solve(A, [rhs.get(km, 0) for km in Km])
    return {Sm[i]: g[i] for i in range(len(Sm)) if g[i]}
def kmul(A, B):
    out = {}
    for a, va in A.items():
        for b, vb in B.items():
            kk = (a[0] + b[0], a[1] + b[1], a[2] + b[2]); out[kk] = out.get(kk, 0) + va*vb
    return {k: v for k, v in out.items() if v}
@lru_cache(maxsize=None)
def gauss_biv(m, n):
    """E[X^m Y^n], (X,Y) ~ N(0,K): dict K-monomial -> int"""
    out = {}
    for r in range(min(m, n) + 1):
        if (m - r) % 2 or (n - r) % 2: continue
        cnt = comb(m, r)*comb(n, r)*factorial(r)
        cnt *= (factorial(m - r)//(2**((m - r)//2)*factorial((m - r)//2))) if m - r else 1
        cnt *= (factorial(n - r)//(2**((n - r)//2)*factorial((n - r)//2))) if n - r else 1
        key = ((m - r)//2, r, (n - r)//2); out[key] = out.get(key, 0) + Fr(cnt)
    return out
@lru_cache(maxsize=None)
def gauss_x(xe):
    """E over x1j, x2j (j = 1,2) iid columns ~ N(0,K): xe = (a11, a12, a21, a22) exponents of x11, x12, x21, x22"""
    a11, a12, a21, a22 = xe
    return kmul(gauss_biv(a11, a21), gauss_biv(a12, a22))
@lru_cache(maxsize=None)
def wish_c(ce, nval):
    return wishart_vec(ce, nval)
@lru_cache(maxsize=None)
def h2(xe):
    """O(2) average of the x-monomial as polynomial in b (Gram of the explicit 2-dim parts): exact, n = 2"""
    tot = sum(xe)
    if tot % 2: return {}
    return match(gauss_x(xe), tot//2, Fr(2))
def apply_wishart_poly(hpoly, nval):
    out = {}
    for beta, cb in hpoly.items():
        for km, v in wishart_vec(beta, nval).items(): out[km] = out.get(km, 0) + cb*v
    return out
class Scheme:
    """Monomials x^xe * y^ye * c^ce, with y1, y2 the e3 components of l1, l2 (strict direction of H'), and c the Gram of
    the remaining 7 spectator directions e4..e10.
      plane2/regmut : O(2) average of x -> h(b), b ~ W_nu; y exact Gaussian (bivariate, covariance K); c ~ W_7; match to W_{D-1}.
      plane10       : W = all 10 transverse directions: exact O(10) moments of (x)(y)(c) -> h10(b), b ~ W_{D-1}.
      ambient       : all 10 transverse components exact Gaussian; match to W_{D-1}."""
    def __init__(self, name, eps):
        self.name = name; self.eps = eps if isinstance(eps, Ser) else Fr(eps); self.D = 11 - 2*self.eps; self.cache = {}
    def transverse(self, xe, ye, ce):
        key = (xe, ye, ce)
        if key in self.cache: return self.cache[key]
        tot = sum(xe) + sum(ye) + 2*sum(ce)
        if tot % 2: self.cache[key] = {}; return {}
        d = tot//2; nm = self.name; Dm1 = self.D - 1
        gy = gauss_biv(ye[0], ye[1])
        if nm == 'plane2' or nm == 'regmut':
            nu = (2 - 2*self.eps) if nm == 'plane2' else (2 - self.eps)
            hb = h2(xe)
            rhs = kmul(kmul(apply_wishart_poly(hb, nu), gy), wish_c(ce, Fr(7))) if (hb and gy) else {}
            g = match(rhs, d, Dm1) if rhs else {}
        elif nm == 'plane10':
            rhs = kmul(kmul(gauss_x(xe), gy), wish_c(ce, Fr(7)))
            g = match(rhs, d, Fr(10)) if rhs else {}
        elif nm == 'ambient':
            rhs = kmul(kmul(gauss_x(xe), gy), wish_c(ce, Fr(7)))
            g = match(rhs, d, Dm1) if rhs else {}
        else: raise ValueError(nm)
        self.cache[key] = g
        return g
if __name__ == '__main__':
    # checks: (1) all schemes agree at eps = 0; (2) l.l = s11 in plane2/plane10; (3) consistency with d4_moments:
    # an 8-dim spectator Gram monomial of D4 equals the expansion c11 -> y1^2 + c11', c12 -> y1 y2 + c12', c22 -> y2^2 + c22'
    import json, sys
    out = {}; agree = True
    for xe in itertools.product(range(3), repeat=4):
        for ye in [(0, 0), (2, 0), (1, 1), (0, 2), (2, 2)]:
            for ce in [(0, 0, 0), (1, 0, 0), (0, 1, 0)]:
                if sum(xe) + sum(ye) + 2*sum(ce) > 8: continue
                r = [Scheme(nm, 0).transverse(xe, ye, ce) for nm in ('plane2', 'plane10', 'ambient', 'regmut')]
                agree &= (r[0] == r[1] == r[2] == r[3])
    out['eps0_all_agree'] = agree
    e = Fr(1, 7)
    def lin(nm, terms):
        S = Scheme(nm, e); acc = {}
        for (xe, ye, ce), c in terms.items():
            for k_, v in S.transverse(xe, ye, ce).items(): acc[k_] = acc.get(k_, 0) + c*v
        return {k_: v for k_, v in acc.items() if v}
    trace1 = {((2, 0, 0, 0), (0, 0), (0, 0, 0)): 1, ((0, 2, 0, 0), (0, 0), (0, 0, 0)): 1, ((0, 0, 0, 0), (2, 0), (0, 0, 0)): 1, ((0, 0, 0, 0), (0, 0), (1, 0, 0)): 1}
    for nm in ('plane2', 'plane10', 'ambient', 'regmut'): out['ll_' + nm] = {str(k_): str(v) for k_, v in lin(nm, trace1).items()}
    import importlib.util
    spec = importlib.util.spec_from_file_location('m4', 'd4_moments.py'); m4 = importlib.util.module_from_spec(spec); spec.loader.exec_module(m4)
    from math import comb as C
    def expand(ce):
        """c11^a c12^b c22^l (8 dims) -> {(ye, ce'): coeff} with c11 = y1^2 + c11', c12 = y1 y2 + c12', c22 = y2^2 + c22'"""
        a, b, l = ce; res = {}
        for i in range(a + 1):
            for j in range(b + 1):
                for r in range(l + 1):
                    ye = (2*i + j, j + 2*r); cp = (a - i, b - j, l - r)
                    res[(ye, cp)] = res.get((ye, cp), 0) + C(a, i)*C(b, j)*C(l, r)
        return res
    cons = True; n = 0
    for nm in ('plane2', 'plane10', 'ambient', 'regmut'):
        S5, S4 = Scheme(nm, e), m4.Scheme(nm, e)
        for xe in itertools.product(range(3), repeat=4):
            for ce in [(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 0), (2, 0, 0), (1, 0, 1), (0, 2, 0)]:
                if sum(xe) + 2*sum(ce) > 8: continue
                lhs = S4.transverse(xe, ce); acc = {}
                for (ye, cp), cf in expand(ce).items():
                    for k_, v in S5.transverse(xe, ye, cp).items(): acc[k_] = acc.get(k_, 0) + cf*v
                acc = {k_: v for k_, v in acc.items() if v}
                cons &= (acc == lhs); n += 1
    out['consistent_with_d4'] = (cons, n)
    print(json.dumps(out, indent=1))
