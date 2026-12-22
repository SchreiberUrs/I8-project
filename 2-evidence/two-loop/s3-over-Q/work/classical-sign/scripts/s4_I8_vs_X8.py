# S4: I8 = (p2 - p1^2/4)/48  versus  X8 = (1/(192 (2pi)^4)) [tr R^4 - (1/4)(tr R^2)^2]
# Real antisymmetric curvature in 2x2 blocks [[0,l_i],[-l_i,0]], Chern roots x_i = l_i/(2 pi).
# tr R^2 = -2 sum l_i^2 ; tr R^4 = +2 sum l_i^4.
import sympy as sp
n = 5                                   # 5 skew eigenvalues: SO(10)/SO(11) tangent bundle; also holds for any n
l = sp.symbols('l1:%d' % (n+1), real=True)
twopi = 2*sp.pi
x = [li/twopi for li in l]
p1 = sum(xi**2 for xi in x)
p2 = sum(x[i]**2*x[j]**2 for i in range(n) for j in range(i+1, n))
I8 = sp.Rational(1,48)*(p2 - p1**2/4)
trR2 = -2*sum(li**2 for li in l)
trR4 =  2*sum(li**4 for li in l)
P8 = trR4 - sp.Rational(1,4)*trR2**2
X8 = P8/(192*twopi**4)
print("I8 + X8 =", sp.simplify(I8 + X8), "  (0 means I8 = -X8)")
# p1 = -(1/8 pi^2) tr R^2 ?
print("p1 + trR2/(8 pi^2) =", sp.simplify(p1 + trR2/(8*sp.pi**2)))
# Calabi-Yau check: SU(4) roots with sum zero (4 nonzero skew eigenvalues), I8 = c4/24
y = sp.symbols('y1:5', real=True)
ys = list(y[:3]) + [-(y[0]+y[1]+y[2])]
p1c = sum(t**2 for t in ys); p2c = sum(ys[i]**2*ys[j]**2 for i in range(4) for j in range(i+1,4))
c4 = sp.prod(ys)
print("CY4: I8 - c4/24 =", sp.expand(sp.Rational(1,48)*(p2c - p1c**2/4) - c4/24))
# complex traces: F = diag(i l_a) anti-Hermitian, x_a = i F_a/(2 pi)·(-1)... use tr_C F^2 = -sum l^2, tr_C F^4 = sum l^4
trF2 = -sum(t**2 for t in ys)*twopi**2; trF4 = sum(t**4 for t in ys)*twopi**4
I8c = (sp.Rational(1,192)*trF2**2 - sp.Rational(1,96)*trF4)/twopi**4
print("CY4: I8 - [(1/192)(trF^2)^2 - (1/96) trF^4]/(2pi)^4 =", sp.expand(sp.Rational(1,48)*(p2c - p1c**2/4) - I8c))
# alpha bookkeeping: 2 kappa^2 = (2pi)^5 l^9, T2 = 1/(2 pi l^3)
L = sp.symbols('l11', positive=True)
k2 = twopi**5*L**9; T2 = 1/(twopi*L**3)
alpha = L**6/384
print("2k^2 T2 /(192 (2pi)^4) - 2 alpha =", sp.simplify(k2*T2/(192*twopi**4) - 2*alpha))
b1 = 1/(twopi**4*3**2*2**13)
print("2k^2 b1 T2 - alpha/192 =", sp.simplify(k2*b1*T2 - alpha/192))
print("T2 - (2pi)^(2/3) (2k^2)^(-1/3) =", sp.simplify(T2 - twopi**sp.Rational(2,3)*k2**sp.Rational(-1,3)))
# IIA cross-check of f_R4: (2 pi^2/3) (lp^6/64) with lp = l11 (2pi)^(-1/3)
lp = L*twopi**sp.Rational(-1,3)
print("(2pi^2/3) lp^6/64 - l11^6/384 =", sp.simplify(sp.Rational(2,3)*sp.pi**2*lp**6/64 - L**6/384))
