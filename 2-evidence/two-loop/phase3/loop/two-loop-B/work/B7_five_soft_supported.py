"""Invariant projective ghost support filtration at five soft momenta and two opposite hard legs."""
from collections import Counter
from itertools import combinations,combinations_with_replacement,permutations,product
from functools import cache
from pathlib import Path
from hashlib import sha256
import json
R=Path(__file__).resolve().parent
A=Path(__import__('pathlib').Path(__file__).resolve().parents[3]/'vendor/Codex/2026-11-08/continue-the-i8-deformation-proof-project/outputs')
U=(0,)*4
def add(x,y):return tuple(a+b for a,b in zip(x,y))
PER=[(p,(-1)**sum(a>b for j,a in enumerate(p) for b in p[j+1:])) for p in permutations(range(4))]
def kostant():
    rho=(7,5,3,1)
    for sg in product((-1,1),repeat=4):
        mu=tuple(sorted((a*b for a,b in zip(sg,rho)),reverse=True))
        i=sum(a<0 for a in mu)+sum(a+b<0 for a,b in combinations(mu,2))
        wt=tuple((a-b)//2 for a,b in zip(mu,rho))
        yield i,-sum(wt),wt
def census(h):
    out=[]
    for i,root_sum,wt in kostant():
        g=h-4-i
        for x in range(6):
            for y in range(6-x):
                # Pure normal N = W tensor det(W)^(-1), rank four, scalar boost -3.
                num=x+2*y-15-3*g-root_sum
                if num<0 or num%3:continue
                out.append(dict(i=i,g=g,ce_weight=wt,ce_boost=root_sum,x=x,y=y,pole_extra=num//3,soft_engineering_plus_first_boost=18+g))
    return out
def mul(C,D):
    z=Counter()
    for a,x in C.items():
        for b,y in D.items():z[add(a,b)]+=x*y
    return z
@cache
def ext(k):
    return [tuple(-int(i in subset) for i in range(4)) for subset in combinations(range(4),k)]
@cache
def syms(k,n):
    return Counter(tuple(map(sum,zip(*ws))) if ws else U for ws in combinations_with_replacement(ext(k),n))
def irr(C,w):
    # All weights here are in W* units; det twists have already been stripped.
    rho=(3,2,1,0)
    z=sum(sg*C.get(tuple(w[i]+rho[i]-rho[p[i]] for i in range(4)),0) for p,sg in PER)
    assert z>=0
    return z
def vertex(h,windows):
    out=[]
    for row in windows:
        x,y=row['x'],row['y']
        if x+y!=5:continue
        i=row['i'];g=row['g'];j=row['pole_extra'];wt=row['ce_weight']
        for xe,ye in product(range(x+1),range(y+1)):
            if 5+xe+ye!=18+g:continue
            if g%2:continue # five tensor weights integral, multiplication by det^(g/2)
            v={U:1}
            for k,n in [(3,x-xe),(2,xe),(4,y-ye),(3,ye),(1,j)]:v=mul(v,syms(k,n))
            req=tuple(c-g//2-3-j for c in wt);z=irr(v,req)
            if z:out.append(dict(h=h,degree=i,normal=j,x=x,y=y,ell_X=xe,ell_Y=ye,required=req,multiplicity=z))
    return out
def main():
    allw={h:census(h) for h in (1,2,3)}
    v={h:vertex(h,r) for h,r in allw.items()}
    nonpure={h:[(a,(36+3*h-a)) for a in range(8)] for h in (1,2,3)}
    assert all(q>30 for h in nonpure for a,q in nonpure[h])
    for h,t in allw.items():
        assert all(r['pole_extra']<=((14-3-3*h+10)//3) for r in t)
        print('h',h,'windows',len(t),'normal orders',sorted(Counter(r['pole_extra'] for r in t).items()),'all-vertex',v[h],flush=True)
    files=[Path(__file__),R/'B5-pure-translation-ledger.md',R/'B7_soft_resonance.py']
    for s in ('095906','122421','122850','123025','125120','125454'):files+=list(A.glob(f'I8-all-order-20261109-{s}*.md'))
    p=R/'B7-five-soft-supported.json';p.write_text(json.dumps(dict(windows=allw,all_vertex=v,nonpure_required_doubled=nonpure,inputs={q.name:sha256(q.read_bytes()).hexdigest() for q in files}),separators=(',',':'))+'\n')
    print(sha256(p.read_bytes()).hexdigest())
if __name__=='__main__':main()
