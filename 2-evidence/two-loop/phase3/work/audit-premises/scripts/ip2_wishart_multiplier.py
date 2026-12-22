"""Audit (premises), independent check IP2: two-vector Wishart moments and the S3 normal-Wick multiplier.
For the Gram matrix G=(u w; w v) of two centred Gaussian vectors in R^nu with per-component covariance K,
E exp(t11 u + t22 v + t12 w) = det(1 - 2 K T)^(-nu/2), T = (t11 t12/2; t12/2 t22).
Checks, for every GL2 type (2l1,2l2) with h = l1+l2 <= 6 and general symbolic K:
  E[u^(l1-l2) (uv-w^2)^l2] = 2^h (nu/2)_l1 ((nu-1)/2)_l2 K11^(l1-l2) det(K)^l2,
  2 d/dnu log(...) at nu = 2  =  H_l1 + 2 sum_{a<=l2} 1/(2a-1).
Also: the S3 statement 'the marked operation on uv-w^2 is 6 det K' and the D2/N=1 value E[uv-w^2] = nu(nu-1)det K.
Exact (sympy). Independent code (no project script imported). Run: python -B ip2_wishart_multiplier.py
"""
import sympy as sp, hashlib, json
nu = sp.Symbol('nu'); K11, K12, K22 = sp.symbols('K11 K12 K22')
t11, t12, t22 = sp.symbols('t11 t12 t22')
K = sp.Matrix([[K11, K12], [K12, K22]]); T = sp.Matrix([[t11, t12/2], [t12/2, t22]])
X = sp.expand(1 - (sp.eye(2) - 2*K*T).det())
HMAX = 6
# series of (1-X)^(-nu/2) up to total t-degree 2*HMAX... we need degree up to 2*h in loop components = degree h in Gram entries
ser = 0
for j in range(HMAX + 1):
    ser += sp.rf(nu/2, j)*X**j/sp.factorial(j)
P = sp.Poly(sp.expand(ser), t11, t22, t12)
coeffs = {}
for mon, c in P.terms():
    if sum(mon) <= HMAX: coeffs[mon] = c
u, v, w = sp.symbols('u v w')
def E(poly):
    q = sp.Poly(sp.expand(poly), u, v, w); tot = 0
    for (a, b, c), co in q.terms():
        tot += co*coeffs.get((a, b, c), 0)*sp.factorial(a)*sp.factorial(b)*sp.factorial(c)
    return sp.expand(tot)
detK = K11*K22 - K12**2
rows = []; allok = True
for h in range(1, HMAX + 1):
    for l2 in range(0, h//2 + 1):
        l1 = h - l2
        mom = E(u**(l1 - l2)*(u*v - w**2)**l2)
        pred = 2**h*sp.rf(nu/2, l1)*sp.rf((nu - 1)/2, l2)*K11**(l1 - l2)*detK**l2
        ok1 = sp.expand(mom - pred) == 0
        mult = sp.simplify((2*sp.diff(pred, nu)/pred).subs(nu, 2))
        target = sp.harmonic(l1) + 2*sum(sp.Rational(1, 2*a - 1) for a in range(1, l2 + 1))
        ok2 = sp.simplify(mult - target) == 0
        allok &= ok1 and ok2
        rows.append([l1, l2, str(mult), bool(ok1), bool(ok2)])
g = E(u*v - w**2)
marked = sp.factor(2*sp.diff(g, nu).subs(nu, 2))
out = dict(types=rows, all_ok=bool(allok), E_uv_minus_w2=str(sp.factor(g)), marked_operation_on_uv_minus_w2_at_nu2=str(marked),
           at_nu_1_minus_2eps=str(sp.factor(g.subs(nu, 1 - 2*sp.Symbol('epsilon')))))
s = json.dumps(out, indent=1); print(s); print('result sha256:', hashlib.sha256(s.encode()).hexdigest())
