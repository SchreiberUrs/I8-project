"""Track D, INSTR-D-0005 (D5.2 copy of d4_breakdown.py, d5g file names): non-vacuity check.  Per-topology-group Laurent coefficients (eps^-1, eps^0) of the assembled
two-point function in each scheme, for one case.  Groups: sunset (x,y), nested (vertex + line), same-line (double
insertion on one line), kite (insertions on two different lines).  Shows that the groups carry overall poles that
cancel only in the sum.  Run: python3 -B d5g_breakdown.py CASE   (writes d5g_breakdown_<case>.json)"""
import json, sys, time, hashlib
from fractions import Fraction as Fr
import sympy as sp
from d4_series import S as Ser
from d4_ibp import Ctx
from d5g_moments import Scheme
from d5g_assemble import load, graph_value, SCHEMES

eps = sp.Symbol('epsilon'); h = sp.Rational(11, 2) - eps
_gexp = {}
def gamma_series(cls):
    """[eps^-1, eps^0] Laurent coefficients of prod_j Gamma(j h)^e_j, h = 11/2 - eps, by the exact first-order rules
    Gamma(a + b eps) = Gamma(a)(1 + b psi(a) eps + ...)  and  Gamma(-n + b eps) = (-1)^n/(n! b eps)(1 + b psi(n+1) eps + ...)"""
    if cls not in _gexp:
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
        _gexp[cls] = [C, sp.expand(C*L)] if p == 1 else [sp.Integer(0), C]
    return _gexp[cls]

def laurent(tot):
    """(eps^-1, eps^0) coefficients of sum_class R_class * Gamma-class"""
    pole, fin = sp.Integer(0), sp.Integer(0)
    for cls, R in tot.items():
        r = [sp.Rational(x.numerator, x.denominator) for x in R.c]
        g = gamma_series(str(cls))
        pole += r[0]*g[0]
        fin += r[0]*g[1] + r[1]*g[0]
    return sp.expand(pole), sp.expand(fin)

def group(key):
    s1, s2, _ = key.split('|')
    if {s1, s2} == {'x', 'y'}: return 'sunset'
    if s1 in 'xy' or s2 in 'xy': return 'nested'
    if s1 == s2: return 'same-line'
    return 'kite'

if __name__ == '__main__':
    case = sys.argv[1]; t0 = time.time()
    d = load(case); E = Ser([0, 1]); ctx = Ctx(E); out = {}
    for nm in SCHEMES:
        sch = Scheme(nm, E); gt = {}
        for key, gr in sorted(d['graphs'].items()):
            gv = graph_value(gr, sch, ctx); g = group(key); gt.setdefault(g, {})
            for k, v in gv.items(): gt[g][k] = gt[g].get(k, 0) + v
        res = {}
        for g in ('sunset', 'nested', 'same-line', 'kite'):
            p, f = laurent({k: v for k, v in gt.get(g, {}).items() if v})
            res[g] = {'pole': str(p), 'finite': str(f), 'pole_float': float(p), 'finite_float': float(f)}
        tp = sum(sp.sympify(res[g]['pole']) for g in res); tf = sum(sp.sympify(res[g]['finite']) for g in res)
        res['sum'] = {'pole': str(sp.expand(tp)), 'finite': str(sp.expand(tf))}
        out[nm] = res
        print(case, nm, json.dumps({g: (res[g].get('pole_float'), res[g].get('finite_float')) for g in res}), 'sum', res['sum'], flush=True)
    canon = json.dumps(dict(case=case, groups=out), sort_keys=True)
    open(f'd5g_breakdown_{case}.json', 'w').write(canon)
    print('time %.0fs' % (time.time() - t0), 'result sha256:', hashlib.sha256(canon.encode()).hexdigest())
