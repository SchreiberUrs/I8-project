#!/usr/bin/env python3
"""G4b audit: (1) A18 gravitino second-class inverse  Gamma^{ij} (delta_jk - Gamma_j Gamma_k/9) = -delta^i_k  in 10 spatial dims;
(2) Route-U pole polynomial identities quoted in sec-anomaly and B10; (3) B13/B14 radion-row algebra (character bookkeeping)."""
import numpy as np, sympy as sp
s1=np.array([[0,1],[1,0]],dtype=complex); s2=np.array([[0,-1j],[1j,0]]); s3=np.diag([1,-1]).astype(complex); I2=np.eye(2)
def kron(*ms):
    o=np.array([[1]],dtype=complex)
    for m in ms: o=np.kron(o,m)
    return o
G=[]
for k in range(5):
    G.append(kron(*[s3]*k,s1,*[I2]*(4-k))); G.append(kron(*[s3]*k,s2,*[I2]*(4-k)))
d=10
ok=True
for i in range(d):
    for k in range(d):
        acc=np.zeros((32,32),dtype=complex)
        for j in range(d):
            Gij=G[i]@G[j]-(i==j)*np.eye(32)
            X=(j==k)*np.eye(32)-G[j]@G[k]/9
            acc+=Gij@X
        ok &= np.allclose(acc,-(i==k)*np.eye(32))
print("(1) Gamma^{ij}(delta_jk - Gamma_j Gamma_k/9) = -delta_ik in d=10:", ok)
s,t=sp.symbols('s t'); u=-s-t
B=(s**2+t**2+u**2)**3; D=(s*t*u)**2
print("(2) s^6+t^6+u^6 = B/4+3D:", sp.expand(s**6+t**6+u**6-(B/4+3*D))==0)
print("    438(s^6+t^6+u^6)-53 s^2t^2u^2 = 219/2 B + 1261 D:", sp.expand(438*(s**6+t**6+u**6)-53*D-(sp.Rational(219,2)*B+1261*D))==0)
# (3) radion row: Phi kills boundaries and brackets of closed even weights; G acts with characters
#     G O_H = 3/2 O_H, G U = 3/2 U, G V0 = -5/2 V0 ; GJ(V)-J(GV) = s_H F + (C8,V)  (killed by Phi).
#     Psi = 1/4 Phi pi (G+5/2). Then Psi(O_H) = 1/4*(3/2+5/2)*Phi(O_H) = Phi(O_H); Psi J(V0) = 1/4 Phi (J(G V0)+5/2 J(V0)) = 0;
#     Psi J(U) = 1/4 (3/2+5/2) Phi J(U) = Phi J(U).
chi_O,chi_U,chi_V=sp.Rational(3,2),sp.Rational(3,2),sp.Rational(-5,2)
print("(3) Psi(O_H)/Phi(O_H) =",(chi_O+sp.Rational(5,2))/4, "; Psi J(V0) coefficient =",(chi_V+sp.Rational(5,2))/4, "; Psi J(U)/Phi J(U) =",(chi_U+sp.Rational(5,2))/4)
