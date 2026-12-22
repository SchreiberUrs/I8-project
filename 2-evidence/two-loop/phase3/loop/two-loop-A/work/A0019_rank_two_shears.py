"""Rational rank-two dual shears for ordinary physical cuts and conserving soft jets.

Use exact integer nullspace charts and never construct amplitudes at poles.
The nonzero separating determinants certify genericity in characteristic zero.
"""
from fractions import Fraction as Q
from itertools import combinations
from math import gcd
from functools import reduce
from random import Random
from time import perf_counter
import hashlib
import json
from A0013_angular_transfer import controls

def add(*xs):return tuple(map(sum,zip(*xs)))
def scale(k,x):return tuple(k*i for i in x)
def dot(a,h):return sum(x*y for x,y in zip(a,h))
def cross(x,y):return x[0]*y[1]-x[1]*y[0]
def hard(m,rng):
    h=[tuple(rng.randrange(-4000,4001) for _ in range(5)) for i in range(m-1)]
    return h+[scale(-1,add(*h))]
def cuts(m):
    return [I for k in range(2,1+m//2) for I in combinations(range(m),k) if 2*k!=m or 0 in I]
def canonical(row):
    d=reduce(gcd,map(abs,row));assert d
    if next(x for x in row if x)<0:d=-d
    return tuple(q//d for q in row)
def kernel(u):
    D=cross(*u[:2]);assert D
    return [(-cross(x,u[1]),-cross(u[0],x))+tuple(D*int(i==j) for i in range(2,len(u))) for j,x in enumerate(u[2:],2)]
def form(u,I):
    total=add(*(u[i] for i in I))
    return [2*cross(x,total) if i in I else 0 for i,x in enumerate(u)]
def masses(u,I,t):return dot(form(u,I),t)
def orthogonal_shear(u,t,a,b):
    return [scale(ti,add(scale(x[0],b),scale(-x[1],a))) for x,ti in zip(u,t)]
def digest(v):return hashlib.sha256(json.dumps(v,separators=(',',':')).encode()).hexdigest()
def ordinary(m,rng):
    h=hard(m,rng);a,b=[tuple(rng.randrange(-30,31) for _ in range(5)) for j in (0,1)]
    u=[(dot(a,x),dot(b,x)) for x in h];N=kernel(u);C=cuts(m)
    rows=[tuple(dot(form(u,I),z) for z in N) for I in C]
    dc=len(set(map(canonical,rows)))
    assert dc==(1 if m==4 else len(C))
    A,B=[tuple(rng.randrange(-200,201) for x in N) for j in (0,1)]
    aa,bb=[[dot(z,c) for z in rows] for c in (A,B)]
    assert all(bb)
    slopes=[str(Q(x,y)) for x,y in zip(aa,bb)]
    assert len(set(slopes))==dc
    for c,values in ((A,aa),(B,bb)):
        t=add(*(scale(ci,k) for ci,k in zip(c,N)))
        v=orthogonal_shear(u,t,a,b)
        assert add(*v)==(0,)*5 and all(not dot(x,y) for x,y in zip(h,v))
        assert all(q==2*dot(add(*(v[i] for i in I)),add(*(h[i] for i in I))) for I,q in zip(C,values))
    return dict(m=m,channels=len(C),distinct_projective_mass_forms=dc,distinct_pencil_roots=len(set(slopes)),
                inputs=dict(h=h,U=[a,b],chart_directions=[A,B]),pencil_sha256=digest(slopes))
def soft(m,rng):
    # At s=0 the soft longitudinal momentum vanishes and the dual is a nonzero x.
    r=(0,0,0,0,1);x=tuple(rng.randrange(-50,51) for j in range(4))+(0,)
    b=tuple(rng.randrange(1,51) for j in range(5));h=hard(m-1,rng)
    u=[(dot(x,k),dot(b,k)) for k in h];N=kernel(u);D=cross(*u[:2])
    z0=Q(-u[1][0],D);z1=Q(u[0][0],D)
    coeff=rng.sample(range(-10007,10008),len(N))
    t=add((z0,z1)+(0,)*(m-3),*(scale(ti,z) for ti,z in zip(coeff,N)))
    v=orthogonal_shear(u,t,x,b)
    assert add(*v)==scale(-1,x)
    longitudinal=[(0,)*5]+h;dual=[x]+v
    assert add(*longitudinal)==add(*dual)==(0,)*5
    q=[2*dot(add(*(dual[i] for i in I)),add(*(longitudinal[i] for i in I))) for I in cuts(m)]
    assert all(q),[(I,z) for I,z in zip(cuts(m),q) if not z]
    # Keep all but the first hard momentum fixed under h0=sr.
    # The first two hard dual coefficients solve a pair of equations with a unit determinant at s=0.
    samples=[]
    for s in (Q(1,7),Q(-1,11),Q(2,17)):
        H=[add(h[0],scale(-s,r))]+h[1:]
        U=[(dot(x,k),dot(b,k)) for k in H]
        rhs=add((0,1),*(scale(-v,k) for v,k in zip(t[2:],U[2:])))
        det=cross(*U[:2]);T=[Q(cross(rhs,U[1]),det),Q(cross(U[0],rhs),det)]+list(t[2:])
        V=orthogonal_shear(U,T,x,b)
        hh=[scale(s,r)]+H;vv=[x]+V
        assert add(*hh)==add(*vv)==(0,)*5 and all(not dot(a,b) for a,b in zip(hh,vv))
        regs=[2*dot(add(*(hh[i] for i in I)),add(*(vv[i] for i in I))) for I in cuts(m)]
        assert all(regs);samples.append([str(s),len(regs)])
    return dict(m=m,ordinary_soft_masses=len(q),regular_recoils=samples,minimum_absolute_mass=str(min(map(abs,q))),
                inputs=dict(h=h,x=x,b=b,r=r),mass_sha256=digest(list(map(str,q))))
def main():
    rng=Random(928317);st=perf_counter();ordinary_rows=[];soft_rows=[]
    for m in range(4,11):controls();ordinary_rows.append(ordinary(m,rng))
    for m in (7,9):soft_rows.append(soft(m,rng))
    print(json.dumps(dict(generic=ordinary_rows,soft=soft_rows,seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()
