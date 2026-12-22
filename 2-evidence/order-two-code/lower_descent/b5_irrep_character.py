"""Independent B5 irreducible characters by Freudenthal recursion.

Coordinates are twice orthogonal weights, as in b5_character_audit.
Only dominant weights are recursed; Weyl symmetry recovers the rest.
"""
import b5_character_audit as w
from itertools import combinations_with_replacement,permutations,product
from functools import lru_cache
from fractions import Fraction as F
import numpy as np

roots=[]
for i in range(5):
    roots.append(tuple(2 if a==i else 0 for a in range(5)))
    for j in range(i+1,5):
        for sg in [-1,1]:roots.append(tuple(2 if a==i else 2*sg if a==j else 0 for a in range(5)))

def dot(a,b):return sum(x*y for x,y in zip(a,b))
def dominant(a):return tuple(sorted(map(abs,a),reverse=True))

@lru_cache(None)
def irrep(h):
    h=tuple(h);par=h[0]%2;norm=dot(h,h)
    candidates=[]
    for mu in combinations_with_replacement(range(par,h[0]+1,2),5):
        mu=mu[::-1]
        if all(sum(mu[:j])<=sum(h[:j]) for j in range(1,6)) and dot(mu,mu)<=norm:candidates.append(mu)
    candidates.sort(key=lambda z:dot(z,z),reverse=True)
    mult={h:1};hr=tuple(a+int(b) for a,b in zip(h,w.rho));hn=dot(hr,hr)
    for mu in candidates:
        if mu==h:continue
        total=0
        for alpha in roots:
            for k in range(1,2*h[0]+2):
                nu=tuple(a+k*b for a,b in zip(mu,alpha))
                if dot(nu,nu)>norm:break
                total+=dot(nu,alpha)*mult.get(dominant(nu),0)
        mur=tuple(a+int(b) for a,b in zip(mu,w.rho));den=hn-dot(mur,mur)
        assert den>0,(h,mu,den)
        val=F(2*total,den);assert val.denominator==1 and val>=0,(h,mu,val)
        if val:mult[mu]=int(val)
    weights={}
    for mu,m in mult.items():
        for pm in set(permutations(mu)):
            for sg in product([-1,1],repeat=5):weights[tuple(a*b for a,b in zip(pm,sg))]=m
    ch=w.fromdict(weights);assert ch.dim()==w.dim_irrep(h),(h,ch.dim(),w.dim_irrep(h))
    return ch

if __name__=='__main__':
    import b5_extension_dimensions as b
    for h,ch in [((2,2,2,2,0),b.fs[1]),((3,3,1,1,1),b.rho),((4,4,0,0,0),b.W),((4,2,2,2,0),b.DF)]:
        got=irrep(h);assert got.sparse()==ch.sparse();print('PASS',h,got.dim(),flush=True)
