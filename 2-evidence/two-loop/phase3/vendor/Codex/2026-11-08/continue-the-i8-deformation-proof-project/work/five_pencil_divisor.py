"""Determinantal four-plane boundary and reconstruction windows on the five-form pencil."""
from fractions import Fraction as Q
from itertools import combinations
from math import prod
import numpy as np,json
import five_quartic_pencil as P

def det(a):
    a=np.array([[Q(x) for x in row] for row in a],dtype=object);v=1
    for j in range(len(a)):
        k=next((i for i in range(j,len(a)) if a[i,j]),None)
        if k is None:return 0
        if k!=j:
            a[[j,k]]=a[[k,j]];v=-v
        z=a[j,j];v*=z
        for k in range(j+1,len(a)):
            a[k,j:]-=a[j,j:]*(a[k,j]/z)
    return v
def trim(a):
    a=list(a)
    while a and a[-1]==0:a.pop()
    return a
def mul(a,b):
    z=[0]*(len(a)+len(b)-1)
    for i,c in enumerate(a):
        for j,d in enumerate(b):z[i+j]+=c*d
    return trim(z)
def div(a,b):
    a=trim(a);b=trim(b);q=[0]*max(0,(len(a)-len(b)+1))
    while len(a)>=len(b):
        j=len(a)-len(b);v=Q(a[-1])/b[-1];q[j]=v
        for i,x in enumerate(b):a[i+j]-=v*x
        a=trim(a)
    return trim(q),a
def gcd(a,b):
    while b:a,b=b,div(a,b)[1]
    return [v/Q(a[-1]) for v in a]
def val(a,x):return sum(v*x**i for i,v in enumerate(a))
def interpolate(vals):
    A=np.array([[Q(i)**j for j in range(len(vals))] for i in range(len(vals))],dtype=object)
    return list(P.reverse(A)@np.array(vals,dtype=object))
def diff(a):return [i*z for i,z in enumerate(a) if i]
def cross(O,B):
    return (P.radical(O+B)-P.radical(O-B))*Q(1,2)
def monic(a):return [Q(v)/a[-1] for v in a]
def bmatrix(Z):
    return np.array([[Z[a,2*i]*Z[b,2*i+1]-Z[a,2*i+1]*Z[b,2*i] for a,b in P.skew] for i in range(6)],dtype=object)
def major(a,idx):
    return a[np.ix_(idx,idx)]
def pencil(Z,seed):
    import random
    rng=random.Random(seed);basis=P.nullforms(Z)
    Od=sum((rng.randint(-5,5)*A for A in basis),0*P.O0)
    f=lambda z:P.O0+z*Od
    jac=lambda z:det([cross(f(z),B) for B in basis])
    D=interpolate([jac(z) for z in range(6)])
    assert all(val(D,z)==jac(z) for z in [-2,7]) and len(trim(D))==6
    assert gcd(D,diff(D))==[1]
    C0=Z.T@P.O0@Z;C1=Z.T@Od@Z
    def mass(C,i,j):
        a,b=2*i,2*j
        return C[a,b+1]*C[a+1,b]-C[a,b]*C[a+1,b+1]
    mats=[np.array([[mass(C0+z*C1,i,j) for j in range(6)] for i in range(6)],dtype=object) for z in range(11)]
    G=interpolate([det(M[:5,:5]) for M in mats])
    assert monic(G)==monic(mul(D,D))
    cuts=[P.coefficients(lambda z:mass(C0+z*C1,i,j)) for i,j in P.edges]
    cuts+=[P.coefficients(lambda z:sum(mass(C0+z*C1,i,j) for i,j in combinations((0,a,b),2))) for a,b in combinations(range(1,6),2)]
    assert all(gcd(D,q)==[1] for q in cuts)
    for i,q in enumerate(cuts):
        assert gcd(q,diff(q))==[1] and all(gcd(q,r)==[1] for r in cuts[:i])
    assert len(P.rref([list(P.radical(f(z))) for z in (0,1,-1)])[1])==3
    return dict(seed=seed,determinant=tuple(map(str,monic(D))),gram_constant=str(G[-1]/(D[-1]**2)),checks='rank-4 entire pencil, square-free five planar points, separated from 25 simple cut quadratics')
def main():
    db=[]
    for j in [425,428,430]:
        Z=P.frame(j,j+17);r=pencil(Z,140);db.append(dict(frame=j,**r));print(db[-1],flush=True)
    (P.root/'five-pencil-divisor.json').write_text(json.dumps(db,indent=2))
if __name__=='__main__':main()
