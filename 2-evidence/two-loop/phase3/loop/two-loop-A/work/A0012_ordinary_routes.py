"""Count distinct ordered, generically routed denominator products with a nonempty
physical or FP species assignment. Packed Boolean reachability counts each
assignment of external labels to blocks once, independent of the species sum.
"""
from A0012_ordinary_species import ordinary,FP,insert,comps
from itertools import product
from collections import defaultdict,Counter
from functools import cache
from math import comb,prod
from time import perf_counter
import json,sys
P='HCS';G='vw';POS=[]
for k in product(P,repeat=3):POS.append(('P',k))
for phys in range(3):
    for i in P:
        for a,b in product(G,repeat=2):
            k=[a,b];k.insert(phys,i);POS.append((phys,tuple(k)))
IDS={k:i for i,k in enumerate(POS)}
PHY=(1<<27)-1;FIX=((1<<12)-1)<<27;GHO=((1<<36)-1)<<27
@cache
def endpoint(dat):
    ans=0
    for j,(r,k) in enumerate(POS):
        if r=='P':ok=ordinary(k,dat)
        else:
            ghost=[v for v in k if v in G];ok=FP(*ghost,insert(k[r],dat))
            assert ok==FP(*reversed(ghost),insert(k[r],dat))
        if ok:ans|=1<<j
    return ans
@cache
def transition(dat,axis):
    by=Counter()
    for j,(r,k) in enumerate(POS):
        a=k[axis]
        for b in (P if a in P else G):
            if a in P:ok=ordinary((a,b),dat)
            else:
                ok=FP(a,b,dat);assert ok==FP(b,a,dat)
            if not ok:continue
            v=list(k);v[axis]=b;l=IDS[r,tuple(v)]
            by[l-j]|=1<<j
    return tuple(by.items())
@cache
def step(mask,ops):
    s=0
    for delta,sub in ops:
        if delta>=0:s|=(mask&sub)<<delta
        else:s|=(mask&sub)>>(-delta)
    return s
def kinds(m):return (bool(m&PHY),bool(m&FIX),bool(m&GHO),bool(m))
def lists(cap):
    return [v for n in range(sum(cap)+1) if n<=10 for v in comps(n) if all(i<=j for i,j in zip(v,cap))]
def sumhist(a,b):return tuple(i+j for i,j in zip(a,b))
@cache
def mul(a,b):return prod(comb(i+j,i) for i,j in zip(a,b))
def calculate(cap,shape=False):
    dat=lists(cap);allowed=set(dat);edges=[{} for _ in range(3)];right={};last={}
    for a in dat:
        cands=[(v,sumhist(a,v),mul(a,v)) for v in dat if sumhist(a,v) in allowed]
        right[a]=[(ab,endpoint(v),coef) for v,ab,coef in cands if endpoint(v)]
        last[a]=[(ab,endpoint(v),transition(v,2),coef) for v,ab,coef in cands if any(v) and (endpoint(v) or transition(v,2))]
        for j in range(3):
            edges[j][a]=[(ab,transition(v,j),coef) for v,ab,coef in cands if any(v) and transition(v,j)]
    H={v:{(0,endpoint(v)):1} for v in dat if endpoint(v)}
    stage=[]
    for ax in range(3):
        for v in dat:
            base=H.get(v,{})
            for ab,ops,coef in edges[ax][v]:
                out=H.setdefault(ab,{})
                for (e,m),n in base.items():
                    t=step(m,ops)
                    if t:
                        key=(e+(1<<(4*ax) if shape else 1),t);out[key]=out.get(key,0)+n*coef
        stage.append(sum(map(len,H.values())))
    res=defaultdict(lambda:[0]*4)
    for v,base in H.items():
        for ab,end,coef in right[v]:
            for (e,m),n in base.items():
                ok=kinds(m&end)
                if ok[3]:
                    z=res[ab,e];u=n*coef
                    for i in range(4):z[i]+=int(ok[i])*u
    # If paths zero and one carry no insertions, one shift on path two can
    # represent either the empty or the full label set. No other shift
    # coincides for generic momenta modulo their one conservation relation.
    dup=defaultdict(lambda:[0]*4);bare=endpoint((0,0,0))
    for v in dat:
        if any(v):
            z=kinds(bare&endpoint(v));dup[v,0]=list(map(int,z))
    T={}
    for v in dat:
        if any(v):
            m=step(bare,transition(v,2));n=endpoint(v)
            if m and n:T[v]={(1,m,n):1}
    for v in dat:
        base=T.get(v,{})
        for ab,end,ops,coef in last[v]:
            if not ops:continue
            D=T.setdefault(ab,{})
            for (e,m,n),val in base.items():
                u=step(m,ops);w=step(n,ops);k=val*coef
                if u and w:
                    key=e+1,u,w;D[key]=D.get(key,0)+k
                first=kinds(m&end);second=kinds(w&bare)
                if first[3] and second[3]:
                    z=dup[ab,e<<8 if shape else e]
                    for j in range(4):z[j]+=k*int(first[j] and second[j])
    for key,z in dup.items():
        if any(z):
            for i,b in enumerate(z):
                res[key][i]-=b;assert res[key][i]>=0
    return res,dup,stage
def jsondata(x,shape):
    ans={}
    for (v,e),z in sorted(x.items()):
        if z[-1]:
            k=','.join(map(str,v));w=[1+((e>>(4*i))&15) for i in range(3)] if shape else e+3
            ans.setdefault(k,[]).append([w,*z])
    return ans
def run(cap,shape):
    t=perf_counter();x,d,s=calculate(cap,shape)
    return dict(routes=jsondata(x,shape),duplicate_pairs=jsondata(d,shape),stage_states=s,seconds=perf_counter()-t,
       columns=['edges or ordered path lengths','physical','FP with first path physical','FP any path','union'],
       normalization='fixed generic external momentum conservation, ordered path directions k,l,P_left-k-l; all propagator factors commute; no automorphism quotient')
if __name__=='__main__':
    cap=tuple(map(int,sys.argv[1].split(','))) if len(sys.argv)>1 else (10,10,10)
    print(json.dumps(run(cap,len(sys.argv)>2),indent=2))

