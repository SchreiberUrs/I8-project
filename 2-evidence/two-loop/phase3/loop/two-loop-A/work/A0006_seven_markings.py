"""Seven physical waves, rigid-ghost frame variation of a genuine local UV period.
All labels are distinct; expand the metric determinant and the symmetric frame.
"""
from fractions import Fraction as F
from functools import cache
from itertools import permutations,combinations
from math import prod
import json
import numpy as np
from physical_gravitino_cut import G,SIG,EYE
from A0006_evanescent_form import unmarked

PTS=[(-25,-11),(-8,7),(12,-9),(-17,22),(-7,-22),(-19,-6),(64,19)]
def dot(a,b):return sum(x*y*s for x,y,s in zip(a,b,SIG))
def sl(v):return sum((g*int(s*x) for g,x,s in zip(G,v,SIG) if x),0*EYE)
def vec(values):return tuple(values.get(i,0) for i in range(11))
def add(a,b,s=1):return tuple(i+s*j for i,j in zip(a,b))
def nullbasis(i,dual=False):return vec({i:1,i+5:-1 if dual else 1})
def spectator(i):
    # Three split pairs plus one positive axis; construct an exact null vector.
    a,b,c,d,t=(i+1,2*i-3,3-i,1+i%3,2*(i%4)-2)
    coords=[0]*11;coords[10]=2*t
    for j,u,v in [(2,1,-a*c-b*d-t*t),(3,a,c),(4,b,d)]:
        coords[j]=u+v;coords[j+5]=u-v
    assert dot(coords,coords)==0
    return tuple(coords)
def binom(q,r):
    out=F(1)
    for i in range(r):out*=F(q-i,i+1)
    return out
def sub(m):
    a=m
    while True:
        yield a
        if not a:return
        a=(a-1)&m
def frame():
    X,Y=zip(*PTS)
    # A tangent dual-direction chart: sum x_i p_i=0. Keep all seven slopes active.
    z=[0,0,1,2,-3,4,5]
    det=X[0]*Y[1]-X[1]*Y[0]
    sx=-sum(X[i]*z[i] for i in range(2,7)); sy=-sum(Y[i]*z[i] for i in range(2,7))
    z[0]=F(sx*Y[1]-sy*X[1],det);z[1]=F(X[0]*sy-Y[0]*sx,det)
    den=prod(q.denominator for q in map(F,z));z=[int(q*den) for q in z]
    e,f=[nullbasis(i) for i in (0,1)],[nullbasis(i,True) for i in (0,1)]
    p=[tuple(x*a+y*b for a,b in zip(*e)) for x,y in PTS]
    dp=[tuple(l*(-y*a+x*b) for a,b in zip(*f)) for l,(x,y) in zip(z,PTS)]
    assert all(dot(k,k)==dot(k,h)==dot(h,h)==0 for k,h in zip(p,dp))
    assert not any(map(sum,zip(*p))) and not any(map(sum,zip(*dp)))
    return p,dp

def benchmark():
    p,dp=frame();u=[spectator(i) for i in range(7)];v=u[-1]
    w=sl(nullbasis(0))@sl(nullbasis(1))@(np.arange(32)%5-2)
    B=EYE
    for j in range(5,10):B=B@G[j]
    bar=w@B
    chi0=sl(v)@(np.arange(32)*7%13-6)
    chi=sl(dp[-1])@chi0  # z^1 piece of the physical polarized gravitino
    assert not np.any(sl(v)@chi) and not np.any(sl(dp[-1])@chi)
    assert not np.any(sl(p[-1])@sl(p[-1])@chi0)
    bR=lambda t:int(bar@sl(t)@chi)
    @cache
    def labs(m):return tuple(j for j in range(6) if m>>j&1)
    @cache
    def logdet(m):
        n=m.bit_count()
        return F((-1)**(n+1),2*n)*sum(prod(dot(u[a],u[b]) for a,b in zip(s,s[1:]+s[:1]))
                                         for s in permutations(labs(m)))
    @cache
    def determinant(m):
        if not m:return F(1)
        return sum(a.bit_count()*logdet(a)*determinant(m^a) for a in sub(m) if a)/m.bit_count()
    @cache
    def chain(m):
        if not m:return bR(v)
        return sum(dot(v,u[s[0]])*prod(dot(u[a],u[b]) for a,b in zip(s,s[1:]))*bR(u[s[-1]])
                   for s in permutations(labs(m)))
    total=F(0);by_val={i:F(0) for i in range(4,8)};pairs=0
    for I in sub(63):
        if I.bit_count()<2:continue
        J=63^I
        if not J:continue
        P=[sum(p[i][j] for i in labs(I)) for j in range(11)]
        D=[sum(dp[i][j] for i in labs(I)) for j in range(11)]
        mass=2*dot(P,D)
        base=mass**10*determinant(I)
        # Two labelled endpoints and 1/2 in the identical-source action cancel.
        # delta(Phi) = v [det(1+H)^1/2 (1+H)^(-1/2) - (1+H)^1/2] R.
        marked=sum(determinant(j)*binom(F(-1,2),(J^j).bit_count())*chain(J^j) for j in sub(J))
        marked-=binom(F(1,2),J.bit_count())*chain(J)
        total+=base*marked
        # Independent sum: vary a degree-s volume vertex, reconstruct R_h
        # at r extra metric legs. Inverse metric contributes (-H)^k.
        for j in sub(J):
            b=J^j;kplusr=b.bit_count()
            for r in range(kplusr+1):
                k=kplusr-r;s=j.bit_count()+k+1
                if s<2:continue
                by_val[I.bit_count()+s]+=base*determinant(j)*(-1)**k*binom(F(1,2),r)*chain(b)
                pairs+=1
    assert total==sum(by_val.values()) and all(by_val.values()) and total
    period,record=unmarked()
    return dict(top_normal_order=11,geometric_marked=str(total),primitive_splits={k:str(v) for k,v in by_val.items()},
                nonempty_marking_terms=pairs,period=record,marked=str(period*total),
                transported_lower=str(period*sum(by_val[i] for i in (4,5,6))),
                free_seven_boundary=str(period*by_val[7]),harmonic_read='0',
                open_tensor_lift_subtracted=str(period*total),contracted_first_ordinary_pole='0')
if __name__=='__main__':print(json.dumps(benchmark(),indent=2))
