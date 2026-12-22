from fractions import Fraction as F
import cmath, math
O=F(-545146102434538042914176,5); Kc=F(38330585327428456142403,20)
print("Kc/O", Kc/O)
def units(a,b,s,al=F(1)):
    W=-a*b/4; G=-a*a*b/4; U=s*b**3; K=-16*s*al*a**4*b
    return W,G,U,K
for a,b,s in [(F(-1,4),F(-1,8),1),(F(3),F(-7,5),1),(F(2,3),F(5),-1),(F(-1),F(1),-1)]:
    W,G,U,K=units(a,b,s)
    print(a,b,s,"W,G,U,K=",W,G,U,K," inv=",K**3*W**12/(G**12*U))
W,G,U,K=units(F(-1,4),F(-1,8),1)
print("classical -K^3/(GW) per alpha^3:",-K**3/(G*W), " G^2u^3/W, u=-K/G:", G**2*(-K/G)**3/W)
print("G^12/W^13",G**12/W**13)
for s in (1,-1):
    g=s*1j
    print("sigma",s, cmath.exp(-9j*s*math.pi/4)/(1j*cmath.exp(-5.5*cmath.log(g))))
# criterion 4096 x^3 = h^2 T rho check: h^2=-4 (units k^4hb^2), T=1/(2^10 3^5) (pi^-10), rho=-9/512
x3=F(-4)*F(1,2**10*3**5)*F(-9,512)/4096
print("x^3 =",x3, F(1,2**29*27))
