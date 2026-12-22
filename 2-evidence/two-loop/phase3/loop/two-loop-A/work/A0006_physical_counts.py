"""Exact gauge-independent sizes in the physical, grade-zero normal Ward complex.
Retain one residual GL4 weight, Spin7 scalars and then a single GL4 isotype.
No modular character evaluation.
"""
from collections import Counter,defaultdict
from functools import cache
from itertools import permutations,product,combinations_with_replacement
from pathlib import Path
from math import comb,prod
import sys,json
sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'work/order2-explicit/runtime-local'))
from flint import fmpz_mpoly_ctx

R=fmpz_mpoly_ctx.get(('X','Y','Z'))
xyz=R.gens()
one=xyz[0]**0;zero=one*0
spin=list(product((-1,1),repeat=3))
vec=[(0,0,0)]+[tuple(s if j==i else 0 for j in range(3)) for i in range(3) for s in (-2,2)]
rho=(5,3,1);L=22
def sign(p):return (-1)**sum(i>j for n,i in enumerate(p) for j in p[n+1:])
def mon(v):return prod(x**a for x,a in zip(xyz,v))
def powers(weights,unit,cap,exterior):
    ret=[one]+[zero]*cap
    for w in weights:
        m=mon(tuple(unit+s for s in w))
        for j in (range(cap,0,-1) if exterior else range(1,cap+1)):
            ret[j]=ret[j]+m*ret[j-1]
    return ret
S=powers(spin,1,8,True);V=powers(vec,2,11,False)
ALT=zero
for perm in permutations(range(3)):
    for ss in product((-1,1),repeat=3):
        # product (1-e^-alpha) = sum sign(w) e^(w rho-rho); fixed shift +10.
        ALT+=sign(perm)*prod(ss)*mon(tuple(10+ss[i]*rho[perm[i]]-rho[i] for i in range(3)))
@cache
def single(w,d):
    return sum((S[p]*V[(d-p)//2] for p in range(min(d,8)+1) if (d-p)%2==0 and (d+p)//2>=w),zero)
@cache
def pair(i,j,d):
    p=sum((single(i,k)*single(j,d-k) for k in range(d+1)),zero)*ALT
    h={}
    for exp,c in p.terms():
        a,b,e=(int(v)-10-d for v in exp)
        if a>=b>=e>=0:
            assert c>0
            h[a,b,e]=int(c)
    return h
def tensor_ghost(lam,g):
    if not g:return {lam:1}
    if g==1:
        return {v:1 for s in spin if (v:=tuple(a+b for a,b in zip(lam,s)))[0]>=v[1]>=v[2]>=0}
    out=Counter()
    for a,b in combinations_with_replacement(spin,2):
        v=[x+y+z+r for x,y,z,r in zip(lam,a,b,rho)]
        if 0 in v or len(set(map(abs,v)))!=3:continue
        perm=sorted(range(3),key=lambda i:-abs(v[i]))
        out[tuple(abs(v[i])-r for i,r in zip(perm,rho))]+=sign(perm)*prod(1 if x>0 else -1 for x in v)
    return {k:n for k,n in out.items() if n}
tensor_ghost=cache(tensor_ghost)
@cache
def count(weights,g):
    i,j,k,l=weights
    total=0
    for d in range(21+g):
        A=pair(i,j,d);B=pair(k,l,20+g-d)
        for lam,m in A.items():
            total+=m*sum(n*B.get(v,0) for v,n in tensor_ghost(lam,g).items())
    return total
def raw(w,d):
    return sum(comb(8,p)*comb(6+(d-p)//2,6) for p in range(min(d,8)+1)
               if (d-p)%2==0 and (d+p)//2>=w)
def torus(w,g):
    v=[1]+[0]*(20+g)
    for wt in w:
        v=[sum(v[d-k]*raw(wt,k) for k in range(d+1)) for d in range(21+g)]
    return v[-1]*comb(7+g,7)
def main():
    target=(3,3,2,2);r=(3,2,1,0); signed=Counter()
    for perm in permutations(range(4)):
        w=tuple(sorted((a+b-r[i] for a,b,i in zip(target,r,perm))))
        signed[w]+=sign(perm)
    signed={w:c for w,c in signed.items() if c}
    result={}
    for g in (0,1,2):
        terms={w:c*count(w,g) for w,c in signed.items()}
        result[g]=dict(raw_weight=torus(target,g),spin7_scalar=count(tuple(sorted(target)),g),
                       spin7_and_gl4_highest=sum(terms.values()),weyl_summands=len(terms))
        assert 0<result[g]['spin7_and_gl4_highest']<=result[g]['spin7_scalar']
    assert result[1]['spin7_and_gl4_highest']<=result[0]['spin7_and_gl4_highest']+result[2]['spin7_and_gl4_highest']+1
    print(json.dumps(result,indent=2))
if __name__=='__main__':main()
