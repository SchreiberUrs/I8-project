"""Explicit finite, rational lower probes for the fixed-H9 CHI9 adjoint.
A translated simplex is unisolvent, and exact polynomial box enclosures
ensure that every one of its points supports the stationary recursion.
Coordinates are (e, 3 Witt pairs and U of square 2, f).
"""
from fractions import Fraction as F
from itertools import combinations
from random import Random
from math import comb
from pathlib import Path
import json
class Box:
    def __init__(self,a,d=0):self.a=a;self.d=d
    def __add__(self,b):
        if not isinstance(b,Box):b=Box(b)
        return Box(self.a+b.a,self.d+b.d)
    __radd__=__add__
    def __neg__(self):return Box(-self.a,self.d)
    def __sub__(self,b):return self+-b
    def __mul__(self,b):
        if not isinstance(b,Box):b=Box(b)
        return Box(self.a*b.a,abs(self.a)*b.d+abs(b.a)*self.d+self.d*b.d)
    __rmul__=__mul__
    def __truediv__(self,n):return self*F(1,n)
    def safe(self):return abs(self.a)>self.d
def dot(p,q):
    return p[0]*q[8]+p[8]*q[0]+sum(p[i]*q[i+3]+p[i+3]*q[i] for i in range(1,4))+2*p[7]*q[7]
def null(x):
    tail=-sum(x[i]*x[i+3] for i in range(3))-x[6]*x[6]
    return (1,*x,tail)
def add(*vs):return tuple(map(sum,zip(*vs)))
def mul(q,v):return tuple(q*x for x in v)
def masses(ps,top):
    return [dot(u,u) for n in range(2,top+1) for ids in combinations(ps,n) for u in (add(*ids),)]
def ordinary(n,k,rad):
    ps=[];params=[]
    for i in range(1,n+1):
        if i<=k:
            t=Box(1,rad);pars=[i,0,0,-i,0,0,0]
            q=mul(t,null([Box(j,rad) for j in pars]));params.extend([1,*pars])
        else:
            pars=[1]+[0]*7+[1];q=tuple(Box(j,rad) for j in pars);params.extend(pars)
        ps.append(q)
    tests=masses(ps,n)
    assert all(a.safe() for a in tests)
    return params,len(tests)
def rigid(params,rad):
    ps=[];ts=[]
    for i in range(7):
        j=8*i;t=Box(params[j],rad);ts.append(t);ps.append(mul(t,null([Box(z,rad) for z in params[j+1:j+8]])))
    v=null([Box(z,rad) for z in params[56:]])
    Q=mul(-1,add(*ps));B=2*dot(Q,v);A=dot(Q,Q);p8=mul(A,v);p9=add(mul(B,Q),mul(-1,p8))
    allp=[mul(B,p) for p in ps]+[p8,p9]
    tests=[B,A,p9[0],*ts]+masses(allp,7)
    assert all(dot(p,p).a==0 for p in allp) and all(q.a==0 for q in add(*allp))
    return all(q.safe() for q in tests),len(tests),B.a,A.a,p9[0].a
def main():
    rad=F(1,2**48);profiles=[];total=0
    for n in range(1,9):
        for k in range(n+1):
            base,count=ordinary(n,k,rad);variables=8*k+9*(n-k);d=63+6*n
            # 55 two-form primary parameter components; free reducibility is allowed.
            samples=98*comb(n,k)*256**k*98**(n-k)*comb(variables+d,variables)
            total+=samples
            profiles.append(dict(n=n,physical=k,variables=variables,degree=d,denominators_tested=count,probes=samples))
    rnd=Random(820921)
    for attempt in range(200):
        params=[]
        for i in range(7):params.extend([rnd.choice([-2,-1,1,2]),*(rnd.randrange(-2,3) for _ in range(7))])
        params.extend(rnd.randrange(-2,3) for _ in range(7))
        ok,tests,B,A,ref=rigid(params,rad)
        if ok:break
    else:raise ArithmeticError('No regular box')
    # Keep the odd number of spin legs selected by the rigid spinor.
    rigidpol=2**8*128**9
    assert rigidpol==sum(comb(9,k)*128**9 for k in range(1,10,2))
    nrig=32*rigidpol*comb(63+264,63)
    print(json.dumps(dict(step=str(rad/264),box_radius=str(rad),profiles=profiles,
        local_probes=total,rigid_parameters=params,rigid_tries=attempt+1,rigid_denominators=tests,
        rigid_anchor_checks=[B,A,ref],rigid_variables=63,rigid_degree=264,rigid_probes=nrig,
        full_probes=total+nrig,convention='inclusive integer simplex, multiply every coordinate by the common step and add the supplied anchor; semidefinite Gram uses all indicated rows, including dependent or zero ones'),indent=2))
if __name__=='__main__':main()
