"""Number of species words surviving the B10 one-point boost feasibility
test. Distinguish each field-derivative word, count it once if some virtual
weight assignment works. Does not assume that any allowed tensor is nonzero."""
from A0012_ordinary_species import ordinary,FP,insert
from collections import defaultdict,Counter
from functools import cache,lru_cache
from itertools import product
from math import comb,prod
from time import perf_counter
import json
M={'C':6,'H':4,'S':7,'v':2,'w':5}
DATS=[(i,j,k) for i in range(3) for j in range(2) for k in range(2) if i+j+k<=2]
SM=(8,1,1);X=((0,0,0),)
def contains(d,cap=SM):return all(a<=b for a,b in zip(d,cap))
def add(a,b):return tuple(i+j for i,j in zip(a,b))
def coeff(a,b):return prod(comb(i+j,j) for i,j in zip(a,b))
def reg(k,dat,tag):
    n,c,u=dat;v=(u if tag=='H' else 0,n+c+(u if tag=='C' else 0),0)
    if all(i in 'HCS' for i in k):return bool(ordinary(k,v))
    g=[i for i in k if i in 'vw'];ph=[i for i in k if i in 'HCS']
    return len(g)==2 and FP(*g,insert(ph,v))
@cache
def targets(k,dat,tag,extra):
    if not reg(k,dat,tag):return ()
    n,c,u=dat;mx=-6*n+6*c-2*u;d=2-sum(j in 'Sw' for j in k)//2
    shifts={0}
    if extra and (c or (u and tag=='C')):shifts.add(4)
    return tuple({-(mx-z+2*p) for z in shifts for p in range(max(-d,d-extra),d+1)})
def fwt(s,i):return -M[s]+2*i
def coords(s):return range(M[s]+1)
def prop(s,extra):return (2,0,-2) if extra and s in 'Sw' else (2,) if s in 'Sw' else (0,)
def number(x):return 64*x[0]+8*x[1]+x[2]
@cache
def endpoint(k,dat,tag,extra,right):
    goals=targets(k,dat,tag,extra);mask=0
    if not goals:return 0
    for x in product(*map(coords,k)):
        w=[fwt(s,i) for s,i in zip(k,x)]
        if right:
            ok=any(all(abs(i-v)<=M[s] for i,v,s in zip(p,w,k)) and sum(p)-sum(w) in goals for p in product(*(prop(s,extra) for s in k)))
        else:ok=sum(w) in goals
        if ok:mask|=1<<number(x)
    return mask
@cache
def mapping(s,b,ax,dat,tag,extra):
    goals=targets((s,b),dat,tag,extra);ops=Counter();stride=(64,8,1)[ax]
    for i in coords(s):
        w=fwt(s,i)
        for j in coords(b):
            v=fwt(b,j)
            if any(abs(p-w)<=M[s] and p-w+v in goals for p in prop(s,extra)):
                ops[(j-i)*stride]|=sum(1<<l for l in range(512) if (l//stride)%8==i)
    return tuple(ops.items())
@lru_cache(maxsize=300000)
def apply(m,ops):
    out=0
    for delta,s in ops:
        if delta>=0:out|=(m&s)<<delta
        else:out|=(m&s)>>(-delta)
    return out
def count(tag,E,fam):
    budget=13-E;sl=2*(E-12);space=('HCS',)*3 if fam=='physical' else ('HCS','vw','vw')
    h=defaultdict(dict)
    for dat in DATS:
        if sum(dat)>budget:continue
        for spec in product(*space):
            m=endpoint(spec,dat,tag,sl,False)
            if m:h[dat,sum(dat)][spec,m]=1
    stages=[]
    for ax in range(3):
        for d in sorted(product(*(range(x+1) for x in SM)),key=sum):
            for used in range(budget+1):
                base=h.get((d,used),{})
                if not base:continue
                for u in DATS:
                    n=sum(u);dd=add(d,u)
                    if not n or used+n-1>budget or not contains(dd):continue
                    out=h[dd,used+n-1];scl=coeff(d,u)
                    for (spec,mask),cnt in base.items():
                        for b in space[ax]:
                            op=mapping(spec[ax],b,ax,u,tag,sl)
                            if not op:continue
                            m=apply(mask,op)
                            if m:
                                s=spec[:ax]+(b,)+spec[ax+1:];key=(s,m);out[key]=out.get(key,0)+scl*cnt
        stages.append(sum(map(len,h.values())))
    ans=0
    for (d,used),bag in h.items():
        u=tuple(i-j for i,j in zip(SM,d))
        if used+sum(u)!=budget:continue
        mul=coeff(d,u)
        for (spec,m),v in bag.items():
            if m&endpoint(spec,u,tag,sl,True):ans+=v*mul
    return ans,stages
def main():
    st=perf_counter();raw={}
    for tag,E,fam in product('CH',(12,13),('physical','FP')):
        t=perf_counter();n,stages=count(tag,E,fam);raw[f'{tag},{E},{fam}']=[n,stages,perf_counter()-t]
    print(json.dumps(dict(counts=raw,seconds=perf_counter()-st,scope='eight negative neutral C, one charged C, and the physical H/C remainder; rooted physical paths or fixed physical path and directed FP cycle; each accepted species word once; weights only'),indent=2))
if __name__=='__main__':main()

