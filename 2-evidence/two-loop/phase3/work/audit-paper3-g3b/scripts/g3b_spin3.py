"""G3b audit: transverse Spin(3) facts used by B9.3 (D0 read) and A13.2 (angular multipliers).
(1) zonal spin-l vector (axis s) -> component of weight -2 for a perpendicular axis: two independent models
    (binary forms; explicit 3D harmonic polynomials). (2) The combined normalizer reflection g = rotation by pi
    about the boost axis acts by (-1)^l on zonal vectors and by +1 on weight -2 testers. (3) Angular multipliers
    lambda_{2j} = (1/2) int_{-1}^{1} log(t^2) P_{2j}(t) dt, exact.
Usage: python3 -B g3b_spin3.py <out.json> [B9-zero-recoil.json]
"""
import sys, json
import sympy as sp
from math import comb, factorial
out = {}
LMAX = 22
HMAX = int(__import__("os").environ.get("HMAX", "12"))
# (1a) binary model: x^l y^l with x=(U+V)/sqrt2, y=(V-U)/sqrt2  (rotation by pi/2 about an axis perp. to s)
U, V = sp.symbols('U V')
binary = {}
for l in range(1, LMAX + 1):
    poly = sp.Poly(sp.expand(((U + V)*(V - U))**l), U, V)     # common factor 2^-l dropped
    # weight of U^a V^b = (a-b)/2 ; weight -2 <=> a = l-2
    c = poly.coeff_monomial(U**(l - 2)*V**(l + 2)) if l >= 2 else 0
    formula = (-1)**((l + 2)//2)*comb(l, (l + 2)//2) if l % 2 == 0 else 0
    binary[l] = dict(coeff=int(c), formula=formula, agree=int(c) == formula)
out['binary_model'] = binary
# (1b) harmonic polynomials: zonal Z_l = r^l P_l(x1/r) (axis s = x1); weights w.r.t. rotations about x3
x1, x2, x3, w, wb = sp.symbols('x1 x2 x3 w wb')
harm = {}
for l in range(1, HMAX + 1):
    Pl = sp.legendre(l, sp.Symbol('c'))
    Z = sp.expand(sum(Pl.coeff(sp.Symbol('c'), k)*x1**k*(x1**2 + x2**2 + x3**2)**((l - k)//2)
                      for k in range(l + 1) if (l - k) % 2 == 0))
    # harmonic check
    lap = sp.expand(sp.diff(Z, x1, 2) + sp.diff(Z, x2, 2) + sp.diff(Z, x3, 2))
    Zw = sp.Poly(sp.expand(Z.subs({x1: (w + wb)/2, x2: (w - wb)/(2*sp.I)})), w, wb, x3)
    wt = {}
    for (a, b, cc), coef in Zw.terms():
        wt.setdefault(a - b, sp.Integer(0)); wt[a - b] += abs(coef)
    harm[l] = dict(harmonic=lap == 0, weight_minus2_present=bool(wt.get(-2, 0) != 0),
                   weights_parity_equal_l=all((m - l) % 2 == 0 for m in wt))
out['harmonic_model'] = harm
out['claim_even_l_nonzero'] = all(binary[l]['coeff'] != 0 for l in range(2, LMAX + 1, 2)) and all(harm[l]['weight_minus2_present'] for l in range(2, HMAX + 1, 2))
out['claim_odd_l_zero'] = all(binary[l]['coeff'] == 0 for l in range(1, LMAX + 1, 2)) and all(not harm[l]['weight_minus2_present'] for l in range(1, HMAX + 1, 2))
out['ranges'] = dict(binary_l_max=LMAX, harmonic_l_max=HMAX)
out['binary_formula_agrees'] = all(binary[l]['agree'] for l in range(2, LMAX + 1))
# (2) g = rotation by pi about x3 (boost axis): x1->-x1, x2->-x2. On zonal Z_l: (-1)^l ; on weight -2 monomials: +1
gz = {}
for l in range(1, 9):
    Pl = sp.legendre(l, sp.Symbol('c'))
    Z = sp.expand(sum(Pl.coeff(sp.Symbol('c'), k)*x1**k*(x1**2 + x2**2 + x3**2)**((l - k)//2) for k in range(l + 1) if (l - k) % 2 == 0))
    gz[l] = sp.simplify(Z.subs({x1: -x1, x2: -x2}, simultaneous=True) / Z)
out['reflection_on_zonal'] = {l: str(gz[l]) for l in gz}
out['reflection_on_weight_minus2'] = str(sp.simplify((wb**2).subs(wb, -wb) / wb**2))   # w,wb -> -w,-wb
# (3) angular multipliers
t = sp.Symbol('t')
lam = {}
for j in range(0, 13):
    P = sp.Poly(sp.legendre(2*j, t), t)
    val = 2*sum(cf*sp.Rational(-1, (n + 1)**2) for (n,), cf in P.terms())   # int_{-1}^1 log|t| P dt
    f1 = 2*(-2)**(j - 1)*sp.factorial(j - 1)/sp.factorial2(2*j + 1) if j >= 1 else None
    f2 = 2*(-1)**(j + 1)*sp.factorial2(2*j - 2)/sp.factorial2(2*j + 1) if j >= 1 else None
    lam[2*j] = dict(value=str(val), memo_formula=str(f1), a13_formula=str(f2),
                    agree=(j == 0 and val == -2) or (j >= 1 and val == f1 and val == f2), nonzero=val != 0)
out['angular_multipliers'] = lam
out['angular_all_agree'] = all(v['agree'] for v in lam.values())
if len(sys.argv) > 2:
    b9 = json.load(open(sys.argv[2]))['negative_two_overall_power_of_two_stripped']
    out['b9_zero_recoil_table_matches'] = all(v == (((-1)**((l + 2)//2))*comb(l, (l + 2)//2) if l else 0) for l, v in b9)
json.dump(out, open(sys.argv[1], 'w'), indent=1, default=str)
print({k: out[k] for k in out if k not in ('binary_model', 'harmonic_model', 'angular_multipliers')})
print({l: out['angular_multipliers'][l]['value'] for l in out['angular_multipliers']})
