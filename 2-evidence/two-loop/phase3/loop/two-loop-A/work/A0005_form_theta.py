"""CJS two-CS theta, two scalar F^2 marks from TT graviton-pair volume contacts."""
from collections import defaultdict
from fractions import Fraction as F
from functools import cache
from math import comb,factorial as fac,prod
from itertools import combinations,permutations
from pathlib import Path
from hashlib import sha256
import json
from A0004_tensor import moments
from A0004_vacuum import half_gamma

# Sparse Laurent polynomials in k^2,l^2,(k+l)^2,k.p,l.p and t (p -> t p), p^2=1.
class Poly(dict):
    def __add__(self,other):
        if not isinstance(other,Poly):
            other=const(other)
        out=Poly(self)
        for e,c in other.items():
            out[e]=out.get(e,0)+c
            if not out[e]:
                del out[e]
        return out
    __radd__=__add__
    def __mul__(self,other):
        if not isinstance(other,Poly):
            return Poly({e:c*other for e,c in self.items() if c*other})
        out=defaultdict(F)
        for e,c in self.items():
            for f,v in other.items():
                out[tuple(a+b for a,b in zip(e,f))]+=c*v
        return Poly({e:v for e,v in out.items() if v})
    __rmul__=__mul__
    def __neg__(self): return self*(-1)
    def __sub__(self,o): return self+-o
    def __rsub__(self,o): return const(o)+-self
    def __pow__(self,n):
        out=const(1)
        for i in range(n):
            out=out*self
        return out

def const(x): return Poly({(0,)*6:x}) if x else Poly()

def mono(i,n=1):
    e=[0]*6
    e[i]=n
    return Poly({tuple(e):1})

K,L,M,X,Y,T=[mono(i) for i in range(6)]
Z=(M-K-L)*F(1,2)
delta=K*L-Z**2
gram=delta+2*Z*X*Y-K*Y**2-L*X**2
a=K+T*X
b=L-T*Y
nn=delta+T*((L+Z)*X-(K+Z)*Y)
ns=1680*(delta*a**2+F(1,3)*K*T**2*gram)
nd=560*(3*a*b*nn+(a+b)*T**2*gram)

def shifted(axis,sign,degree):
    # coefficient of t^degree in 1/(K+2tX+t^2), or its L/sign version
    out=Poly()
    for j in range(degree//2+1):
        i=degree-2*j
        out+=mono(axis,-i-j-1)*mono(3+axis,i)*((-1)**(i+j)*comb(i+j,i)*(2*sign)**i)
    return out

@cache
def mu(a,b,c,i,j):
    return (-1)**j*sum(moments(a,b,c,i,j).values(),F(0))

def uv(numerator, distinct):
    groups=defaultdict(Poly)
    for e,c in numerator.items():
        groups[e[-1]]+=Poly({e[:-1]+(0,):c})
    full=Poly()
    base=mono(0,-1 if distinct else -2)*mono(1,-1)*mono(2,-1)
    for order,num in groups.items():
        n=20-order
        if distinct:
            expansion=sum((shifted(0,1,r)*shifted(1,-1,n-r) for r in range(n+1)),Poly())
        else:
            expansion=shifted(0,1,n)
        full+=base*num*expansion
    out=F(0)
    for (ka,lb,mc,i,j,t),coef in full.items():
        assert not t and (i+j)%2==0 and -ka-lb-mc==11+(i+j)//2
        out+=coef*mu(-ka,-lb,-mc,i,j)
    return out,len(full)

def same_nested():
    # After the first bubble the numerator reduces at (k+p)^2=0 to
    # -(147/2) B(k^2) (k^2-p^2)^2. Keep d inside B until the outer pole.
    def b2(j):
        # Gamma(3-d-j) contributes (-1)^(8+j)/(2*(8+j)!) at d=11-2 eps.
        # Return outer residue times sqrt(pi), cancelling part of inner pi^(3/2).
        return (F((-1)**j*fac(8+j),2*fac(8+j))*
                half_gamma(4)/(half_gamma(-4-j)*half_gamma(13+j)))
    return -F(147,2*6144)*(b2(2)-2*b2(1)+b2(0))

def direct_forms(k,l,p,distinct):
    # Independent explicit exterior-blade trace for Euclidean vectors in R^3.
    # Eight spectator axes only label unchanged states. Sum every ordered
    # allocation of spectator axes: 560 on each carrier out of three.
    def dot(a,b): return sum(i*j for i,j in zip(a,b))
    def add(a,b,s): return tuple(i+s*j for i,j in zip(a,b))
    def cross(a,b):
        return tuple(a[(i+1)%3]*b[(i+2)%3]-a[(i+2)%3]*b[(i+1)%3] for i in range(3))
    def mark(h,q,r):
        return tuple(dot(q,r)*hi-qi*dot(r,h) for hi,qi in zip(h,q))
    kp=add(k,p,1)
    lp=add(l,p,-1) if distinct else l
    n=cross(k,l)
    m=cross(kp,lp) if distinct else n
    total=0
    for first in combinations(range(8),2):
        for second in combinations(set(range(8))-set(first),3):
            if distinct:
                total+=(dot(m,mark(n,k,kp))*dot(l,lp)+dot(m,mark(n,l,lp))*dot(k,kp)
                        +dot(m,n)*dot(k,kp)*dot(l,lp))
            else:
                total+=dot(n,mark(mark(n,k,kp),kp,k))+2*dot(n,n)*dot(k,kp)**2
    length=dot(p,p)
    # General p^2 in the Gram determinant before imposing p^2=1.
    kk,ll,zz=dot(k,k),dot(l,l),dot(k,l)
    x,y=dot(k,p),dot(l,p)
    d=kk*ll-zz**2
    g=length*d+2*zz*x*y-kk*y*y-ll*x*x
    aa,bb=kk+x,ll-y
    if distinct:
        expected=560*(3*aa*bb*(d+(ll+zz)*x-(kk+zz)*y)+(aa+bb)*g)
    else:
        expected=1680*d*aa**2+560*kk*g
    assert total==expected,(distinct,total,expected)
    return total

def main():
    k,l,p=(1,2,-1),(3,-2,1),(2,1,3)
    samples=[direct_forms(k,l,p,d) for d in (False,True)]
    s,st=uv(ns,False)
    d,dt=uv(nd,True)
    check=same_nested()
    assert check==s,(check,s)
    print(json.dumps(dict(script_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
         exterior_trace_controls=samples,same_edge_over_pi=str(s),
         different_edges_over_pi=str(d),uv_taylor_laurent_terms=[st,dt],
         summed_six_plus_six_over_pi=str(6*(s+d)),
         euclidean_minus_1_over_12_times_sum=str(-F(1,2)*(s+d))),indent=2))

if __name__=='__main__':
    main()
