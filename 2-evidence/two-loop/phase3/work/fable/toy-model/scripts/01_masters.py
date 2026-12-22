"""
01_masters.py -- verification of the two master integrals and of the reduction engine.

Prints PASS/FAIL lines.  Checks:
 (1) exact d-dimensional formula for the tadpole A(m) and its value at d=3;
 (2) exact d-dimensional formula for the sunset I(M,0,0) (Gamma functions) and its Laurent
     expansion at d = 3 - 2 eps in the MS-bar measure:   1/(16 pi^2) [1/(4 eps) + 1/2 + ln(mu/M)];
 (3) mass dependence of the sunset, I(m1,m2,m3) - I(M,0,0) = ln(M/(m1+m2+m3))/(16 pi^2),
     which is a UV-finite d=3 statement, checked numerically in position space;
 (4) the reduction engine on a UV-finite integrand with a numerator (exercises partial
     fractions, sunset and tadpole^2 pieces) against direct numerical integration in d=3;
 (5) the exact one-loop moments T(n,j;m) used for tadpole^2 pieces (two spot checks).
"""
import sympy as sp
import mpmath as mp
from engine import d, x, y, z, Den, I, A, KL, reduce_vacuum, expand_eps, eps, mu, _T_over_A

ok = True


def report(name, cond):
    global ok
    ok = ok and bool(cond)
    print(("PASS  " if cond else "FAIL  ") + name)


M = sp.Symbol('M', positive=True)
msbar = (mu ** (2 * eps) * (sp.exp(sp.EulerGamma) / (4 * sp.pi)) ** eps)

# (1) tadpole
A_exact = (M ** 2) ** (d / 2 - 1) * sp.gamma(1 - d / 2) / (4 * sp.pi) ** (d / 2)
report("A(m) -> -m/(4 pi) at d=3", sp.simplify(A_exact.subs(d, 3) + M / (4 * sp.pi)) == 0)

# (2) sunset with one massive line: massless bubble inserted into a massive tadpole
I_exact = (M ** 2) ** (d - 3) * sp.gamma(2 - d / 2) * sp.gamma(d / 2 - 1) ** 2 * sp.gamma(3 - d) \
          / ((4 * sp.pi) ** d * sp.gamma(d / 2))
ser = sp.series((I_exact.subs(d, 3 - 2 * eps) * msbar ** 2), eps, 0, 1).removeO()
target = (1 / (16 * sp.pi ** 2)) * (1 / (4 * eps) + sp.Rational(1, 2) + sp.log(mu / M))
diff = sp.simplify(sp.expand_log(sp.expand(ser - target), force=True))
print("   I(M,0,0) exact in d:  (M^2)^(d-3) G(2-d/2) G(d/2-1)^2 G(3-d) / ((4pi)^d G(d/2))")
print("   Laurent expansion    :", sp.simplify(ser * 16 * sp.pi ** 2), " /(16 pi^2)")
report("I(M,0,0) = [1/(4 eps) + 1/2 + ln(mu/M)]/(16 pi^2) + O(eps)", diff == 0)

# (3) mass dependence in d=3 (position space: G(r) = exp(-m r)/(4 pi r))
mp.mp.dps = 30
m1, m2, m3, MM = mp.mpf('0.7'), mp.mpf('1.3'), mp.mpf('2.1'), mp.mpf('1.9')
num = mp.quad(lambda r: (mp.e ** (-(m1 + m2 + m3) * r) - mp.e ** (-MM * r)) / r, [0, 1, 10, mp.inf]) / (16 * mp.pi ** 2)
ana = mp.log(MM / (m1 + m2 + m3)) / (16 * mp.pi ** 2)
report("I(m1,m2,m3)-I(M,0,0) = ln(M/(m1+m2+m3))/(16 pi^2)   [numeric %s vs %s]" % (mp.nstr(num, 12), mp.nstr(ana, 12)),
       abs(num - ana) < mp.mpf(10) ** (-20))

# (4) engine vs direct numerical integration for a UV-finite integrand with numerator k.l
a1, a2, a3, a4, a5 = [sp.Rational(n_, 10) for n_ in (7, 13, 9, 17, 11)]     # masses
integrand = KL * Den(x, a1 ** 2) * Den(x, a2 ** 2) * Den(y, a3 ** 2) * Den(y, a4 ** 2) * Den(z, a5 ** 2)
red = reduce_vacuum(integrand)
pole, fin = expand_eps(red)
val_engine = sp.N(fin.subs(mu, 1) / (16 * sp.pi ** 2), 25)


def Gpair(ma, mb):
    # Fourier transform of 1/((p^2+ma^2)(p^2+mb^2)) and its radial derivative
    ma, mb = mp.mpf(ma), mp.mpf(mb)
    g = lambda r: (mp.e ** (-ma * r) - mp.e ** (-mb * r)) / (4 * mp.pi * r * (mb ** 2 - ma ** 2))
    return g, lambda r: mp.diff(g, r)


ga, dga = Gpair(sp.N(a1, 30), sp.N(a2, 30))
gb, dgb = Gpair(sp.N(a3, 30), sp.N(a4, 30))
gc = lambda r: mp.e ** (-mp.mpf(sp.N(a5, 30)) * r) / (4 * mp.pi * r)
# int_k int_l (k.l) f(k) g(l) h(k+l) = - int d^3x grad Ga . grad Gb Gc
val_num = -mp.quad(lambda r: 4 * mp.pi * r ** 2 * dga(r) * dgb(r) * gc(r), [0, 0.5, 2, 10, mp.inf])
report("reduction engine vs numerical integration (finite integrand with numerator)  [%s vs %s]"
       % (sp.N(val_engine, 12), mp.nstr(val_num, 12)),
       pole == 0 and abs(mp.mpf(str(val_engine)) - val_num) < mp.mpf(10) ** (-12))

# (5) one-loop moments
#   int d^3p/(2pi)^3 1/(p^2+m^2)^3 = 1/(32 pi m^3);  A(m) = -m/(4pi)  => ratio = -1/(8 m^4)
r30 = _T_over_A(3, 0).subs(d, 3)          # times (m^2)^(0-3+1) = m^-4
report("T(3,0;m) = 1/(32 pi m^3)", sp.simplify(r30 * (-1 / (4 * sp.pi)) - 1 / (32 * sp.pi)) == 0)
#   int_p p^2/(p^2+m^2) = -m^2 A(m)
report("T(1,1;m) = -m^2 A(m) (exact in d)", sp.simplify(_T_over_A(1, 1) + 1) == 0)

print("\nALL CHECKS PASSED" if ok else "\nSOME CHECK FAILED")
