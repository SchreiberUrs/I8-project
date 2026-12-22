"""
Track D: check the remnant formula on the VVA toy.
Claim: T_GR - T_ref = 2 * E_{u in S(W)} [ Res^(u) - Res ] + (Lorentz-covariant local terms),
where Res^(u) is the 1/eps residue computed with loop-momentum Wick contractions in the metric g - u u^T
(one direction u removed), and E_{u in S(W)} averages u over the unit circle of the normal plane W = span(e3,e4).
Run after (imports) vva_gr.py.  python3 vva_remnant.py
"""
import sympy as sp, itertools, hashlib
import vva_gr as V
from sympy import I

th = sp.Symbol('theta')
J = sp.symbols('J1:5')
eps, M = V.eps, V.M
def pairsum(G, c):
    k = sum(c)//2
    poly = sp.Poly(sp.expand(sum(J[a]*G[a,b]*J[b] for a in range(4) for b in range(4))**k), *J)
    coef = poly.coeff_monomial(tuple(c))
    fac = 1
    for x in c: fac *= sp.factorial(x)
    return sp.nsimplify(coef*fac/(2**k*sp.factorial(k)))
def res_rad(k, n):
    return sp.expand(sp.series(V.radial(k, n), eps, 0, 1).removeO()).coeff(eps, -1)

u = sp.Matrix([0, 0, sp.cos(th), sp.sin(th)])
G0 = sp.eye(4); Gu = sp.eye(4) - u*u.T
cache = {}
def delta_res(c, n):
    """E_u[Res^(u)(c) - Res(c)] for monomial exponents c, denominator power n (u averaged over S(W))."""
    key = (tuple(c), n)
    if key not in cache:
        if any(x % 2 for x in c):
            cache[key] = 0
        else:
            k = sum(c)//2
            den = 1
            for x in range(k): den *= (4+2*x)
            d = (pairsum(Gu, c) - pairsum(G0, c))/den
            d = sp.integrate(sp.expand(sp.expand_trig(d)), (th, 0, 2*sp.pi))/(2*sp.pi)
            cache[key] = sp.simplify(d*res_rad(k, n))
    return cache[key]

X = {}
for key, a in V.AMP.items():
    Pl = V.P(a); acc = 0
    for monom, coeff in Pl.terms():
        c = list(monom[:4]); n = monom[4]
        d = delta_res(c, n)
        if d == 0: continue
        ext = sp.Poly.from_dict({(0,)*5 + monom[5:]: coeff}, *V.GENS, domain='QQ_I').as_expr()
        acc += d*ext
    X[key] = sp.expand(2*acc)

a1, a2, b1, b2 = V.a1, V.a2, V.b1, V.b2
k1, k2 = V.k1, V.k2
def levi(*idx): return sp.LeviCivita(*idx)
al, be = sp.symbols('alpha beta')
eqs = []
resid = {}
for key in X:
    mu, nu, lam = key
    loc = sum(levi(mu, nu, lam, s_)*(al*k1[s_] + be*k2[s_]) for s_ in range(4))
    resid[key] = sp.expand(V.results['GR'][key] - V.results['iso'][key] - X[key] - loc)
    eqs += sp.Poly(resid[key], a1, a2, b1, b2).coeffs()
sol = sp.solve(eqs, [al, be], dict=True)
print('X (plane remnant formula) nonzero:', {k: sp.factor(v) for k, v in X.items() if v != 0})
print('local fit of (GR - iso - X):', sol)
ok = bool(sol) and all(sp.expand(r_.subs(sol[0])) == 0 for r_ in resid.values())
print('GR - iso - X is Lorentz-covariant local:', ok)
canon = repr(sorted((k, str(sp.factor(v))) for k, v in X.items() if v != 0)) + '\n' + repr(sol)
open('vva_remnant.out', 'w').write(canon + '\nOK=' + str(ok) + '\n')
print('result sha256:', hashlib.sha256(canon.encode()).hexdigest())
