"""Complete four-origin pure-quadric first-page scalar sieve at W20."""
from itertools import combinations_with_replacement,permutations,product
from collections import Counter
from functools import cache
from math import comb,prod
from pathlib import Path
from hashlib import sha256
import json,sys
from B5_four_soft_page import bott_table,single as old_single,multiplicity as old_mult
R=Path(__file__).resolve().parent
def single(k,a):
    # Highest plane weight a forces the number of plane indices s <= a+1.
    # For fixed s the engineering equation fixes d, the symmetric-power degree.
    nu2=2*k-6+3*a;v=Counter()
    def put(kind,mt,pt,plane,wt,dt,z=1):
        if plane==a and 2*mt-pt==2*nu2:v[kind,mt,tuple(2*x-dt for x in wt)]+=z
    for d in range(2,k+2*a+10):
        for s in range(min(a+1,d)+1):
            n=d-s
            for h in [s+1]+([s-1] if s else []):
                put('B',2*d-2,2*(1-s),h,(n,0,0),2)
                put('F',2*d-1,2*(2-s),h,(n,0,0),1)
            put('B',2*d-2,2*(2-s),s,(n+1,0,0),2)
            if n:put('B',2*d-2,2*(2-s),s,(n,1,0),2)
            put('F',2*d-1,2*(1-s),s,(n,0,-1),1)
        if a<=d+1:put('B',2*d-2,2*(2-a),a,(d+1-a,0,0),2,-1)
    for d,kind in [(3,'X'),(4,'Y')]:
        for s in range(3):
            if 0<=d-s<=3:put(kind,2,2*s,int(s==1),(0,)*(3-d+s)+(-1,)*(d-s),0)
    assert all(q>=0 for q in v.values())
    res=sorted((*t,q) for t,q in v.items() if q)
    if k<=10:assert res==sorted(old_single(k,a))
    return res
PER=[(p,(-1)**sum(i>j for h,i in enumerate(p) for j in p[h+1:])) for p in permutations(range(3))]
rho=(4,2,0)
@cache
def alts(w):
    x=tuple(k+y for k,y in zip(w,rho))
    return [(x[p[0]],x[p[2]],s) for p,s in PER]
@cache
def K3(x,y):
    return sum(comb(x-z+2,2)*comb(y-z+2,2)*comb(z+2,2) for z in range(min(x,y)+1))
@cache
def multiplicity(ws,req):
    # Four alternants and three positive-root denominators.
    if sum(map(sum,ws))!=sum(req):return 0
    if sum(w[0] for w in ws)<req[0] or sum(w[2] for w in ws)>req[2]:return 0
    table={(0,0):1}
    for w in ws:
        out=Counter()
        for (x,y),n in table.items():
            for a,b,s in alts(w):out[x+a,y+b]+=s*n
        table={k:t for k,t in out.items() if t}
    n=0
    for (x,y),t in table.items():
        xx=x-16-req[0];yy=req[2]-y
        if xx<0 or yy<0 or xx%2 or yy%2:continue
        n+=t*K3(xx//2,yy//2)
    assert n>=0
    return n
def run():
    types=[]
    for k in range(31):
        levels=[max(0,k-3)]
        if k>=2:levels.append(max(1,k-2))
        for w in levels:
            a=3+w-k;rr=single(k,a);assert all(t-2*w>=0 for _,t,wp,q in rr)
            types.append((k,w,rr))
    orbit={i:[(de,lam) for ii,de,lam in bott_table() if ii==i] for i in range(7)}
    rr=[];tested=0;counts=Counter();checks=0
    for ids in combinations_with_replacement(range(len(types)),4):
        ks=[types[j][0] for j in ids];K=sum(ks)
        if K>30 or K%3:continue
        tested+=1;ws=[types[j][1] for j in ids];sumw=sum(ws)
        rows=Counter()
        # For each vertical word there is at most one admissible orbit degree.
        for word in product(*(types[j][2] for j in ids)):
            names,mt,ww,ns=zip(*word);i=20+2*sumw-2*K//3-sum(mt)
            if not 0<=i<=6:continue
            x=names.count('X');y=names.count('Y')
            for de,lam in orbit[i]:
                b3=de+x+2*y-9
                if b3<0 or b3%3:continue
                b=b3//3;tw=-i+2*b+2
                req=tuple(u-z-tw for u,z in zip(lam,(5,3,1)))
                if any(req[j]<req[j+1] for j in range(2)):continue
                key=tuple(sorted(ww));n=multiplicity(key,req)
                if checks<80 and n:
                    assert n==old_mult(key,req);checks+=1
                if n:rows[i,b]+=n*prod(ns)
        if rows:
            rr.append(dict(k=ks,w=ws,upper=sum(rows.values()),terms=[[i,b,c] for (i,b),c in sorted(rows.items())]))
            counts[K]+=1
    doc=dict(tested=tested,nonzero_by_K=counts,rows=rr,independent_GL3_checks=checks,
        inputs={q.name:sha256(q.read_bytes()).hexdigest() for q in (Path(__file__),R/'B5_four_soft_page.py',R/'B7-uniform-one-leg.json')})
    p=R/'B7-four-intrinsic-census.json';p.write_text(json.dumps(doc,separators=(',',':'))+'\n')
    print('census',tested,len(rr),dict(counts),'largest k',max(max(v['k']) for v in rr),sha256(p.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':run()

