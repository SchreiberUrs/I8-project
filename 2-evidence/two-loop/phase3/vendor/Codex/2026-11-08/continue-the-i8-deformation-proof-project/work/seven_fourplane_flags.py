"""Balanced seven-label contact flags on a four-plane, with exact transverse Spin(7) multiplicities."""
import json,sys
from collections import Counter
from functools import cache
from itertools import combinations,permutations,product
from math import prod,factorial
from pathlib import Path
import four_flag_dimension as F
root=Path(__file__).resolve().parent

def sign(p):return (-1)**sum(a>b for i,a in enumerate(p) for b in p[i+1:])
def wc(mu,p):return tuple(v+j-i for i,(v,j) in enumerate(zip(mu,p)))
@cache
def comps(c,n):return list(F.comp(c,n))
@cache
def coefficient(c,cs,cap):
    if min(cap)<0:return 0
    if not cs:return int(not any(cap))
    d=cs[0]
    if len(cs)==1:return int(all(x%d==0 for x in cap))
    return sum(coefficient(c,cs[1:],tuple(sorted((x-d*y for x,y in zip(cap,u)),reverse=True)))
               for u in comps(c,len(cap)) if all(x>=d*y for x,y in zip(cap,u)))

def balanced(N,c,lam,sg):
    lam=tuple(x for x in lam if x)
    if not lam:return int(c==0 and (not sg or N<=1))
    weights=Counter()
    for p in permutations(range(len(lam))):
        cap=wc(lam,p)
        if min(cap,default=0)>=0:weights[tuple(sorted(cap,reverse=True))]+=sign(p)
    s=0
    for cs in F.types(N):
        den=prod(d**n*factorial(n) for d,n in Counter(cs).items())
        ch=sum(v*coefficient(c,tuple(reversed(cs)),cap) for cap,v in weights.items() if v)
        s+=factorial(N)//den*(-1)**((N-len(cs))*sg)*ch
    assert s%factorial(N)==0 and s>=0
    return s//factorial(N)

spin=list(product((-1,1),repeat=3))
exterior=[Counter(tuple(map(sum,zip(*t))) if t else (0,0,0) for t in combinations(spin,k)) for k in range(9)]
weyl=Counter()
for p in permutations(range(3)):
    for eps in product((-1,1),repeat=3):
        rho=(5,3,1);w=tuple(a-eps[i]*rho[j] for i,(a,j) in enumerate(zip(rho,p)))
        weyl[w]+=sign(p)*prod(eps)
@cache
def inv(deg):
    if min(deg)<0 or max(deg)>8:return 0
    out=Counter({(0,0,0):1})
    for k in deg:
        z=Counter()
        for u,c in out.items():
            for v,d in exterior[k].items():z[tuple(a+b for a,b in zip(u,v))]+=c*d
        out=z
    return sum(v*out[k] for k,v in weyl.items())
def multiplicity(mu):
    return sum(sign(p)*inv(tuple(sorted(wc(mu,p)))) for p in permutations(range(len(mu))))
def run(N,w):
    d=N-4;res=[]
    for reversed_mu in combinations_with_replacement_8(d):
        mu=tuple(reversed(reversed_mu));n=sum(mu);x=2*(w-8-2*N)+n
        if x%4:continue
        a=x//4;c=4+a;lam=(w-8,w-8,*[a+j for j in mu]);sg=a%2
        if c<0 or min(lam)<0 or any(x<y for x,y in zip(lam,lam[1:])):continue
        s=multiplicity(mu);assert s>=0
        if not s:continue
        v=balanced(N,c,lam,sg)
        if v:res.append(dict(mu=mu,n=n,shape=lam,content=c,twist=sg,spin=s,label=v))
    return res
def combinations_with_replacement_8(d):
    from itertools import combinations_with_replacement
    return combinations_with_replacement(range(9),d)
if __name__=='__main__':
    for w in map(int,sys.argv[1:] or [8,14]):
        for N in (6,7):
            r=run(N,w);v=sum(z['spin']*z['label'] for z in r)
            print(N,w,v,len(r),r if len(r)<8 else '',flush=True)
            if N==6 and w in (8,14):assert v=={8:2,14:7}[w]
            (root/f'{N}-fourplane-contact-flags-{w}.json').write_text(json.dumps(dict(N=N,w=w,total=v,terms=r)))
