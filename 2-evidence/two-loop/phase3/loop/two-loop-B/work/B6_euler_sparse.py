"""Exact sparse integer echelon on the Euler and highest-weight constraints."""
from fractions import Fraction
from functools import reduce
from math import gcd,lcm

def normalize(r):
    if not r:return {}
    d=reduce(gcd,r.values(),0)
    return {i:c//d for i,c in r.items()} if abs(d)>1 else r

def nullspace(rows,n):
    piv={}
    for source in sorted(rows,key=len):
        v=dict(source)
        while v:
            i=min(v)
            if i not in piv:
                piv[i]=normalize(v);break
            p=piv[i];a,b=v[i],p[i];g=gcd(a,b);a//=g;b//=g
            if b!=1:v={j:b*x for j,x in v.items()}
            for j,c in p.items():
                x=v.get(j,0)-a*c
                if x:v[j]=x
                else:v.pop(j,None)
            v=normalize(v)
    basis=[]
    for free in sorted(set(range(n))-set(piv)):
        col={free:Fraction(1)}
        for i in sorted(piv,reverse=True):
            p=piv[i]
            q=-sum(c*col[j] for j,c in p.items() if j in col)/Fraction(p[i])
            if q:col[i]=q
        den=lcm(*(x.denominator for x in col.values()))
        out={j:int(x*den) for j,x in col.items()}
        assert all(sum(c*out.get(j,0) for j,c in r.items())==0 for r in rows)
        basis.append(out)
    return basis

