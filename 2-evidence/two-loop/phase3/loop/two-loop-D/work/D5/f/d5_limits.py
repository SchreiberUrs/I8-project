"""Track D, INSTR-D-0005 (copy of d4_limits.py with d5 file names): eps -> 0 behaviour of assembled results.  Each total is sum_class R_class(eps) prod_j Gamma(j h)^e_j
with h = 11/2 - eps and R_class given as an exact series (d4_assemble.py S mode).  Writes the Laurent coefficients
(eps^-1, eps^0) of the total in closed form.  The Gamma-monomials are expanded by the exact first-order rules
  Gamma(a + b eps) = Gamma(a)(1 + b psi(a) eps + ...),  Gamma(-n + b eps) = (-1)^n/(n! b eps)(1 + b psi(n+1) eps + ...)
(v2: replaces a sympy.series call that was too slow for pole-carrying totals; v1 and v2 agree on gauge1).
Run: python3 -B d5_limits.py PIECE_CASE"""
import json, sys
from fractions import Fraction
import sympy as sp

def gamma_series(cls):
    e = eval(cls); C = sp.Integer(1); L = sp.Integer(0); p = 0
    for j, ej in zip(range(-3, 4), e):
        if not ej: continue
        a, b = sp.Rational(11*j, 2), sp.Integer(-j)
        if a.is_integer and a <= 0:
            assert ej == 1; n = -a; p += 1
            C *= (-1)**n/(sp.factorial(n)*b); L += b*sp.expand_func(sp.polygamma(0, n + 1))
        else:
            C *= sp.gamma(a)**ej; L += ej*b*sp.expand_func(sp.polygamma(0, a))
    assert p <= 1
    return [C, sp.expand(C*L)] if p == 1 else [sp.Integer(0), C]

if __name__ == '__main__':
    case = sys.argv[1]
    d = json.load(open(f'd5_assemble_{case}_S.json'))
    out = {}
    for nm, tot in sorted(d['totals'].items()):
        pole, fin = sp.Integer(0), sp.Integer(0)
        for cls, ser in tot.items():
            r = [sp.Rational(x.numerator, x.denominator) for x in eval(ser, {'Fraction': Fraction})]
            g = gamma_series(cls)
            pole += r[0]*g[0]; fin += r[0]*g[1] + r[1]*g[0]
        pole, fin = sp.expand(pole), sp.expand(fin)
        if pole == 0 and fin == 0: out[nm] = '0'
        elif pole == 0: out[nm] = str(fin)
        else: out[nm] = f'({pole})/epsilon + ({fin})'
        print(case, nm, ':', out[nm], '  [pole %.6g, finite %.6g]' % (float(pole), float(fin)), flush=True)
    json.dump(out, open(f'd5_limits_{case}.json', 'w'), sort_keys=True)
