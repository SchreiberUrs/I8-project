"""Track D, INSTR-D-0004: known-value check of the kite-family reduction (d4_ibp.py) against the classic closed forms
(Chetyrkin-Tkachov), with G(a,b) = Gamma(h-a)Gamma(h-b)Gamma(a+b-h)/(Gamma(a)Gamma(b)Gamma(2h-a-b)), h = D/2, k^2 = 1:
   master kite   F(1,1,1,1,1) = 2 G(1,1) [G(1,2) - G(2, 3-h)] / (D - 4)
   sunset        F(1,0,0,1,1) = G(1,1) G(1, 2-h)
The closed forms are evaluated directly with mpmath Gamma functions (50 digits), independently of the class
bookkeeping in d4_ibp.py.  Run: python3 -B d4_kite_check.py"""
from fractions import Fraction as Fr
import mpmath as mp
from d4_ibp import Ctx, F
mp.mp.dps = 50
def G(a, b, h): return mp.gamma(h - a)*mp.gamma(h - b)*mp.gamma(a + b - h)/(mp.gamma(a)*mp.gamma(b)*mp.gamma(2*h - a - b))
def classval(d, h):
    tot = mp.mpf(0)
    for cls, c in d.items():
        t = mp.mpf(c.numerator)/c.denominator
        for j, e in zip(range(-3, 4), cls):
            if e: t *= mp.gamma(j*h)**e
        tot += t
    return tot
ok = True
for eps in (Fr(1, 13), Fr(2, 7), Fr(-3, 11)):
    ctx = Ctx(eps); hf = Fr(11, 2) - eps; h = mp.mpf(hf.numerator)/hf.denominator; D = 2*h
    kite = classval(F(ctx, (1, 1, 1, 1, 1)), h); kite_cf = 2*G(1, 1, h)*(G(1, 2, h) - G(2, 3 - h, h))/(D - 4)
    sun = classval(F(ctx, (1, 0, 0, 1, 1)), h); sun_cf = G(1, 1, h)*G(1, 2 - h, h)
    r1 = abs(kite/kite_cf - 1); r2 = abs(sun/sun_cf - 1)
    ok &= (r1 < mp.mpf(10)**-40) and (r2 < mp.mpf(10)**-40)
    print('eps', eps, 'kite rel.diff', mp.nstr(r1, 3), ' sunset rel.diff', mp.nstr(r2, 3))
print('known-value check:', ok)
