from fractions import Fraction as F
import cmath, math
G=F(1,512); W=F(-1,128)
gw=G**12/W**13
print("G^12/W^13 =",gw, "= -2^-17?", gw==-F(1,2**17))
heat=F(1,2**10*3**5)          # times 1/pi^10
theta_to_O=F(-9,512)
coef=gw*heat*theta_to_O        # coefficient of h^2/pi^10 on [O]
print("analytic coeff on O (per h^2/pi^10):",coef, coef==F(1,2**36*27))
# Lorentzian: h^2 = -4 k^4 hb^2
pre=gw*heat*(-4)
print("graph coeff on Theta0 per k^4hb^2/pi^10:",pre, pre==F(1,8153726976), 972*2**23)
post=pre*theta_to_O
print("after class ratio:",post, post==F(-1,463856467968), 2**34*27)
# classical: x^3/32 with x^3 = k^4hb^2/(2^29 27 pi^10)
cl=F(1,32)*F(1,2**29*27)
print("classical at char scale:",cl, cl+post==0)
# criterion x^3 = -h^2/(2^31 27 pi^10)
print("x^3/32 + h^2/(2^36 27)=0 <=> x^3 = -h^2 *", F(32,2**36*27), F(1,2**31*27))
# headline [Gamma0] = [{A,B}]/(2^31 27 pi^10 x^3): Gamma0 = coef*[O]; {A,B}= x^3/32 [O]
print("Gamma0/{A,B} * x^3 =", coef/F(1,32), F(1,2**31*27))
# characteristic phase
# D^3 = 4 pi k^2 hb ; 2alpha = D^2/(192 (2pi)^4) -> alpha^3 = D^6/(384^3 (2pi)^12) = 16 pi^2 k^4 hb^2/(384^3 2^12 pi^12)
a3=F(16,384**3*2**12)
print("alpha^3 (per k^4hb^2/pi^10)=",a3, a3==F(1,2**29*27))
# classical from R218: -K^3/(G W) with K = x/128
print("-1/(GW)*(1/128)^3 =", -1/(G*W)*F(1,128)**3)
# R28: G^2(-4a)^3/W
print("G^2(-4)^3/W =", G**2*(-4)**3/W)
# heat multiplier
print("2^-13 pi^-11 (2pi) 4/3^5 -> ", F(1,2**13)*2*4/3**5, F(1,2**10*3**5))
# Wick phase check: real-time per-loop Gaussian vs Euclidean*i continued (sigma=+1, gamma=i)
gam=1j
rt=cmath.exp(1j*math.pi/4)*cmath.exp(-1j*math.pi/4)**10   # temporal * 10 spatial (unit t, dropping sqrt(pi/t))
eu=1j*cmath.exp(-11*cmath.log(gam)/2)
print("real-time per loop",rt," euclid(i*gamma^-11/2)",eu)
# sign sensitivity: flip each factor
import itertools
# geometric units from R218 CURVATURE §4 / R26 CHART §3
sig,lam,r2=1,1j,-2
unscaled=-1j*sig*lam*r2/8
print("unscaled pairing/vector cubic",unscaled)
vs,ps=F(-1,4),F(-1,8)
print("W=",F(-1,4)*vs*ps," G=",F(-1,4)*vs*vs*ps," U=",ps**3)
# Dirichlet(1/2,1/2,1/2) mass
print("Dirichlet mass", math.gamma(.5)**3/math.gamma(1.5), 2*math.pi)
# path rows det
import numpy as np
M=np.array([[-2,1],[1,-2]]); print("det rows",round(np.linalg.det(M)), round(np.linalg.det(np.kron(M,np.eye(5)))), 3**5)
# HEAT constant: (4pi)^-11 * 2^10 * 1/2
print(F(1,4**11)*2**10*F(1,2), F(1,2**13))
# QUINTIC: -16 alpha * (-1/4)^4*(-1/8)
print(-16*F(-1,4)**4*F(-1,8), F(1,128))
# PACKET: -8M * same factor = M/256
print(-8*F(-1,4)**4*F(-1,8))
# CPY check: 2k^2=(2pi)^5 l^9, alpha=l^6/384 -> alpha^3 / (k^4/pi^10) with hbar=1
# k^4 = (2pi)^10 l^18/4 ; alpha^3 = l^18/384^3
print("CPY alpha^3 per k^4/pi^10:", F(1,384**3)/(F(2**10,4)), F(1,2**29*27))
# Wick: per loop real-time / (i*Euclid continued) = sigma
for s in (1,-1):
    g=s*1j
    rt=cmath.exp(-9j*s*math.pi/4); eu=1j*cmath.exp(-11*cmath.log(g)/2)
    print("sigma",s,"ratio",rt/eu)
# Witt-frame volume: Lorentzian 4 complex pairs + 1 real null pair -> real
import itertools
print("(-i)^4 =",(-1j)**4, " Euclid 5 pairs (-i)^5=",(-1j)**5)
