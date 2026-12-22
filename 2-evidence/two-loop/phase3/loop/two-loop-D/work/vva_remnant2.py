"""
Track D: corrected remnant formula on the VVA toy (one loop).
GR moment / covariant-DREG moment = (r/2)_j/(N/2)_j for a monomial with transverse half-degree j
(N = 2 here). Linearizing at r = N - 2 eps against the 1/eps pole gives the remnant
    X2 = sum_monomials coeff * [ -2 * (1/2) * sum_{i<j} 1/(N/2+i) ] * Res_cov(monomial),
where Res_cov is the 1/eps residue with the covariant rule sym(g^k)/(D(D+2)...(D+2k-2)) (g exact 4D).
Claim checked: T_GR - T_iso - X2 is Lorentz-covariant local (alpha eps(k1) + beta eps(k2)).
(The earlier single-direction formula of vva_remnant.py agrees here only because the
transverse quartic terms do not contribute in this toy; this file uses the correct rule.)
Run: python3 vva_remnant2.py
"""
import sympy as sp, hashlib
import vva_gr as V
eps, M = V.eps, V.M
Nn = 2
_rc = {}
def res_cov(c, n):
    key = (tuple(c), n)
    if key in _rc: return _rc[key]
    _rc[key] = _res_cov(c, n)
    return _rc[key]
def _res_cov(c, n):
    if any(x % 2 for x in c): return 0
    k = sum(c)//2
    df = 1
    for x in c: df *= V.dfact(x)
    rule = sp.Integer(df)/sp.prod([V.D + 2*i for i in range(k)]) if k else sp.Integer(1)
    ser = sp.expand(sp.series(rule*V.radial(k, n), eps, 0, 1).removeO())
    return ser.coeff(eps, -1)
def lin_coeff(c):
    j = (c[2] + c[3])//2
    return -sum(sp.Rational(1, 1)/(sp.Rational(Nn, 2) + i) for i in range(j))   # d/dr log (r/2)_j at r=N, times d r/d eps = -2, /2 ... see docstring
X = {}
for key, a in V.AMP.items():
    Pl = V.P(a); acc = 0
    for monom, coeff in Pl.terms():
        c = list(monom[:4]); n = monom[4]
        rc = res_cov(c, n)
        if rc == 0: continue
        lc = lin_coeff(c)
        if lc == 0: continue
        ext = sp.Poly.from_dict({(0,)*5 + monom[5:]: coeff}, *V.GENS, domain='QQ_I').as_expr()
        acc += lc*rc*ext
    X[key] = sp.expand(acc)
a1, a2, b1, b2 = V.a1, V.a2, V.b1, V.b2
al, be = sp.symbols('alpha beta')
eqs = []; resid = {}
for key in X:
    mu, nu, lam = key
    loc = sum(sp.LeviCivita(mu, nu, lam, s_)*(al*V.k1[s_] + be*V.k2[s_]) for s_ in range(4))
    resid[key] = sp.expand(V.results['GR'][key] - V.results['iso'][key] - X[key] - loc)
    eqs += sp.Poly(resid[key], a1, a2, b1, b2).coeffs()
sol = sp.solve(eqs, [al, be], dict=True)
ok = bool(sol) and all(sp.expand(r_.subs(sol[0])) == 0 for r_ in resid.values())
print('X2 nonzero:', {k: sp.factor(v) for k, v in X.items() if v != 0})
print('local fit:', sol, ' covariant-local residual:', ok)
# transverse-quartic sensitivity: does any monomial with j=2 have nonzero residue weight?
j2 = 0
for key, a in V.AMP.items():
    for monom, coeff in V.P(a).terms():
        c = list(monom[:4])
        if (c[2]+c[3])//2 == 2 and res_cov(c, monom[4]) != 0: j2 += 1
print('monomials with transverse half-degree 2 and nonzero residue:', j2)
canon = repr(sorted((k, str(sp.factor(v))) for k, v in X.items() if v != 0)) + '\n' + repr(sol) + '\nOK=' + str(ok)
open('vva_remnant2.out', 'w').write(canon + '\n')
print('result sha256:', hashlib.sha256(canon.encode()).hexdigest())
