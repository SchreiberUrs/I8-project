"""Exact two-parameter weight support of the unoriented 2-plane zonal tensor on split fixed-momentum complements."""
from collections import Counter
from functools import cache
from math import gcd
from random import Random
from time import perf_counter
import json
import numpy as np
from A0013_angular_transfer import controls
from A0019_primitive_price import load
def plus(x,y,negative=False):
    c=Counter(x)
    for k,v in y.items():c[k]+=(-1 if negative else 1)*v
    return {k:v for k,v in c.items() if v}
def times(x,y):
    c=Counter()
    for (i,j),v in x.items():
        for (k,l),w in y.items():c[i+k,j+l]+=v*w
    return {k:v for k,v in c.items() if v}
def sample(D,seed):
    rng=Random(seed);r=D//2;dual=list(range(r,2*r))+list(range(r))+([D-1] if D%2 else [])
    def inner(x,y):return sum(int(x[i])*int(y[j]) for i,j in enumerate(dual))
    u=[[int(i==j) for i in range(D)] for j in range(2)]
    for t in range(5):
        while True:
            v=[rng.randint(-3,3) for i in range(D)];d=inner(v,v)
            if d:break
        for i,t in enumerate(u):
            s=2*inner(v,t);a=[d*j-s*k for j,k in zip(t,v)];g=gcd(*a);u[i]=[j//g for j in a]
    assert all(not inner(x,y) for x in u for y in u)
    mat=[[{((1,0) if i==0 else (0,1)):v[i+r],((-1,0) if i==0 else (0,-1)):v[i]} for i in range(2)] for v in u]
    p,q=mat[0];x,y=mat[1];first=plus(times(p,p),times(q,q));d=plus(times(p,y),times(q,x),True);second=times(d,d)
    A=[{(0,0):1}];B=A.copy()
    for j in range(5):A.append(times(A[-1],first));B.append(times(B[-1],second))
    out={}
    for a in range(0,11,2):
        for b in range(0,a+1,2):
            z=times(A[(a-b)//2],B[b//2]);out[a,b]={k for k,v in z.items() if k[0]>=k[1]>=0 and not k[0]%2 and not k[1]%2}
    return u,out
def main():
    controls();st=perf_counter();rows={}
    for D in (5,6,7,8):
        flags,union=[],{}
        for seed in (3004,5118,9222):
            u,s=sample(D,seed);flags.append(u)
            for k,q in s.items():union.setdefault(k,set()).update(q)
        for (a,b),u in union.items():
            assert (a,b) in u and all(w<=a and w+v<=a+b for w,v in u)
            assert u=={(w,v) for w in range(0,a+1,2) for v in range(0,w+1,2) if w+v<=a+b},(D,a,b,u)
        rows[D]=dict(isotropic_flags=flags,supported_weights=[[a,b,sorted(u)] for (a,b),u in union.items()])
    print(json.dumps(dict(rows=rows,seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()
