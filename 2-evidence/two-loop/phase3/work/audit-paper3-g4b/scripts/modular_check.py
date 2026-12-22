#!/usr/bin/env python3
"""G4b audit: independent check of the B13 modular table (missing cusp term) and of the finite Frobenius example.
Uses Zagier's renormalized triple product  RN int E*(s)E*(t)E(u) dmu = xi(s+t+u-1)xi(s+t-u)xi(s-t+u)xi(-s+t+u)/xi(2u),
xi(z)=pi^(-z/2)Gamma(z/2)zeta(z), full Epstein Z_s = 2 pi^s E*(s)/Gamma(s) = 2 zeta(2s) E(s)."""
import sympy as sp
u=sp.symbols('u')
def xi(z): return sp.pi**(-z/2)*sp.gamma(z/2)*sp.zeta(z)
def marked(s,t):
    pref=4*sp.pi**(s+t)/(sp.gamma(s)*sp.gamma(t))
    expr=pref*xi(s+t+u-1)*xi(s+t-u)*xi(s-t+u)*xi(-s+t+u)/xi(2*u)
    return expr
# numeric Laurent data near u=0 using mpmath through sympy evalf
import mpmath as mp
mp.mp.dps=120
def xin(z):
    if mp.re(z) < 0.5: return xin(1-z)   # functional equation xi(z)=xi(1-z)
    return mp.pi**(-z/2)*mp.gamma(z/2)*mp.zeta(z)
def markedn(s,t,uu):
    return 4*mp.pi**(s+t)/(mp.gamma(s)*mp.gamma(t))*xin(s+t+uu-1)*xin(s+t-uu)*xin(s-t+uu)*xin(-s+t+uu)/xin(2*uu)
s,t=mp.mpf(-1)/2,mp.mpf(5)/2
lim=markedn(s,t,mp.mpf('1e-60'))
target=2*mp.pi**3*mp.zeta(3)/405
print("(w=6,12): s=-1/2,t=5/2  continued marked mean at u->0:", mp.nstr(lim,25))
print("            2 pi^3 zeta(3)/405                          :", mp.nstr(target,25), " agree:", mp.almosteq(lim,target,1e-20))
s,t=mp.mpf(1)/2,mp.mpf(3)/2
eps=mp.mpf('1e-60')
res=markedn(s,t,eps)*eps
print("(w=8,10): s=1/2,t=3/2   residue at u=0:", mp.nstr(res,20), " -4pi^3/9:", mp.nstr(-4*mp.pi**3/9,20), " agree:", mp.almosteq(res,-4*mp.pi**3/9,1e-12))
# cusp y^0 coefficient of Z_{-1/2} Z_{5/2}: constant terms of Z_s: (2pi^s/Gamma(s)) (xi(2s) y^s + xi(2s-1) y^(1-s))
def ct(s): return {s: 2*mp.pi**s/mp.gamma(s)*xin(2*s), 1-s: 2*mp.pi**s/mp.gamma(s)*xin(2*s-1)}
c1,c2=ct(mp.mpf(-1)/2),ct(mp.mpf(5)/2)
y0=sum(a*b for e1,a in c1.items() for e2,b in c2.items() if abs(e1+e2)<1e-30)
print("cusp y^0 coefficient of Z_{-1/2}Z_{5/2}:", mp.nstr(y0,20), " -2pi^2zeta(3)/135:", mp.nstr(-2*mp.pi**2*mp.zeta(3)/135,20))
phi_slope=mp.diff(lambda uu: xin(2*uu-1)/xin(2*uu), mp.mpf('1e-50'))
print("scattering phi(u)=xi(2u-1)/xi(2u) slope at 0:", mp.nstr(phi_slope,15), " -pi/3:", mp.nstr(-mp.pi/3,15))
print("difference marked - unmarked = -(pi/3)*y0:", mp.nstr(-(mp.pi/3)*y0,20), " agree with 2pi^3zeta(3)/405:", mp.almosteq(-(mp.pi/3)*y0,target,1e-20))
# ---- Frobenius example Q x Q[x,y]/(x^2,y^2), trace 2c - 3[1]a + 5[xy]a ----
from fractions import Fraction as F
# summand 2 basis 1,x,y,xy
B=['1','x','y','xy']
def mul(a,b):
    # a,b dicts over basis of Q[x,y]/(x^2,y^2)
    out={k:F(0) for k in B}
    tab={('1','1'):'1',('1','x'):'x',('1','y'):'y',('1','xy'):'xy',('x','1'):'x',('x','y'):'xy',('y','1'):'y',('y','x'):'xy',('xy','1'):'xy'}
    for p,ca in a.items():
        for q,cb in b.items():
            r=tab.get((p,q))
            if r: out[r]+=ca*cb
    return out
tau=lambda a: -3*a['1']+5*a['xy']
e=[{k:F(int(k==b)) for k in B} for b in B]
G=sp.Matrix(4,4,lambda i,j: sp.Rational(tau(mul(e[i],e[j]))))
Gi=G.inv()
dual=[{B[k]:F(int(Gi[k,i].p),int(Gi[k,i].q)) for k in range(4)} for i in range(4)]  # e^i = sum_k Gi[k,i] e_k
E2={k:F(0) for k in B}
for i in range(4):
    pr=mul(e[i],dual[i])
    for k in B: E2[k]+=pr[k]
E1=F(1,2)  # Q summand with trace 2c
print("handle element on Q[x,y]/(x^2,y^2):", {k:str(v) for k,v in E2.items()}, " (B13: 4xy/5)")
print("E^2 on that summand:", {k:str(v) for k,v in mul(E2,E2).items()}, "; on Q summand:", E1*E1, "(B13: E^2=(1/4,0))")
