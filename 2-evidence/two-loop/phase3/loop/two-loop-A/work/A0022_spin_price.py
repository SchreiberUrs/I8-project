"""Select whole-product magnetic components using the exact residual spectator group on the two low-rank charts."""
from collections import Counter,defaultdict
from functools import cache
from itertools import product
from hashlib import sha256
from time import perf_counter
import json,sys
import numpy as np
from A0022_spectator import branch,transform,original,fusion,tensor
from A0022_chart_prices import prepare,D
from B19_mergers import separate
from A0013_angular_transfer import controls
P=65537
@cache
def magnetic(j):
    paths=fusion(j)
    if not paths:return (0,())
    vals=[]
    for m in product(*(range(-a,a+1,2) for a in j)):
        if sum(m):continue
        v=tuple(tensor(j,s,m)%P for s in paths)
        if any(v):vals.append((m,v))
    return len(paths),tuple(vals)
def encode(t,a,b):return (t+4)*81+(a+4)*9+b+4
@cache
def levels(k,chart,q):
    t,ma,mb=transform(q)
    return tuple(sorted({(t,a if chart=='metric' else ma,b) for (s,a,b) in branch()[k]
        if t==s and abs(ma)<=a and (ma-a)%2==0 and abs(mb)<=b and (mb-b)%2==0}))
@cache
def species_groups(w):return tuple(tuple(i for i,c in enumerate(w) if c==b) for b in 'HCS')
def sorted_by_species(v,groups):return tuple(k for ix in groups for k in sorted(v[i] for i in ix))
def minimum_full(rows,cost,d):
    piv={};used=[];det=1
    for key,v in sorted(rows,key=lambda x:cost[x[0]]):
        v=list(v)
        for j in sorted(piv):
            if not v[j]:continue
            g=v[j];w=piv[j];v=[(a-g*b)%P for a,b in zip(v,w)]
        j=next((i for i,a in enumerate(v) if a),None)
        if j is None:continue
        det=det*v[j]%P;inv=pow(v[j],-1,P);piv[j]=[a*inv%P for a in v];used.append(key)
        if len(used)==d:return float(cost[key]),used,det
    raise ArithmeticError(('missing full component basis',len(piv),d))

def certify(chart,rank,lv,front,width,mode):
    t0=perf_counter();ang,direct,comp,outer,lab,keys=prepare(chart,rank,lv,front)
    raw={'separate':ang,'direct':direct,'hybrid':np.minimum(ang,comp),'setup':np.minimum(ang,comp+10**7),
        'inflated':np.minimum(ang,comp*1.5+10**7)}[mode]
    name={k:separate(k,chart)[4:] for k in set(keys[o] for o in outer)}
    signed=defaultdict(dict);allgroups={k:species_groups(w) for k,w in name.items()}
    for ids,k in enumerate(keys):
        if k not in name:continue
        w=name[k];m=lab[outer==ids,4:4+len(w),:3].astype(np.int16)
        code=(m[:,:,0]+4)*81+(m[:,:,1]+4)*9+m[:,:,2]+4
        signed[k]=dict(zip(map(tuple,code.tolist()),map(int,np.flatnonzero(outer==ids)),strict=True))
    ords=np.argsort(-raw,kind='stable');ptr=min(width,len(raw)-1)
    # Price ties are common after compiling. Treat the entire limiting tie, unless every row is tied.
    while ptr<len(raw) and raw[ords[ptr]]==raw[ords[ptr-1]]:ptr+=1
    tail=float(raw[ords[ptr]]) if ptr<len(raw) else 0.
    @cache
    def block(k,profile):
        w=name[k];group=allgroups[k];tt,AA,BB=zip(*profile)
        if chart=='metric':da,ma=magnetic(AA)
        else:da,ma=1,[(AA,(1,))] if sum(AA)==0 else []
        db,mb=magnetic(BB)
        if not ma or not mb:return 0.,(),0,0
        choices=[]
        for a,va in ma:
            for b,vb in mb:
                qs=tuple(encode(t,x+y,x-y) for t,x,y in zip(tt,a,b));j=signed[k][sorted_by_species(qs,group)]
                choices.append((j,tuple(h*g%P for h in va for g in vb)))
        c,selected,minor=minimum_full(choices,raw,da*db)
        return c,tuple(selected),minor,len(choices)
    rem=tail;counts=Counter();peaks=[];digest=sha256()
    for it,u in enumerate(ords[:ptr]):
        i=int(u);raw0=float(raw[i])
        if raw0<=rem:break
        if it%50==0:controls()
        k=keys[outer[i]];w=name[k];q=tuple(tuple(map(int,v)) for v in lab[i,4:4+len(w),:3]);g=allgroups[k]
        v=maxc=0.;win=None;checked=0
        for prof in product(*(levels(c,chart,wt) for c,wt in zip(w,q))):
            p=sorted_by_species(prof,g);v,selected,minor,n=block(k,p);checked+=1
            if v>maxc:
                maxc=v;win=(p,selected,minor,n)
            if maxc>=raw0:break
        new=min(maxc,raw0);counts['frontier_patterns_tested']+=1;counts['compatible_irrep_checks']+=checked
        counts['reduced_patterns']+=new<raw0
        digest.update(str((i,k,checked,new,win)).encode())
        if new>rem or len(peaks)<3:peaks.append(dict(index=i,outer=k,soft_weights=q,price=raw0,spin_price=new,limiting_block=win))
        rem=max(rem,new)
    return dict(rank=rank,level=lv,chart=chart,variant=mode,front=front,raw_max=float(raw.max()),reduced_max=rem,frontier_size=ptr,
        untested_tail=tail,counts=counts,distinct_irrep_tuples=block.cache_info().currsize,frontier_witnesses=peaks,
        exact_nonzero_minor_prime=P,certified_frontier_sha256=digest.hexdigest(),seconds=perf_counter()-t0)
def main():
    controls();start=perf_counter();front=sys.argv[1] if sys.argv[1]!='plain' else None
    w=int(sys.argv[2]);charts=sys.argv[3].split('-');levs=list(map(int,sys.argv[4].split('-')));modes=sys.argv[5].split('-')
    rows=[]
    for r in (3,4):
        for lv in levs:
            for ch in charts:
                for mode in modes:rows.append(certify(ch,r,lv,front,w,mode))
                prepare.cache_clear()
    print(json.dumps(dict(rows=rows,seconds=perf_counter()-start),indent=2))
if __name__=='__main__':main()
