"""Integral n-cohomology in the 576-dimensional K⊗9 coefficient, only dominant weight blocks needed."""
from collections import Counter,defaultdict
from functools import cache
from itertools import permutations
from math import gcd
import json
import soft_ray_ker as K
import soft_hard_hook as H
from soft_deficit import resolution

V=tuple(tuple(2*x for x in w) for w in H.vr)
nil=tuple([H.nilact((v,),i,False) for v in range(9)] for i in range(10))
def encode(cm,s,v):return (cm*256+s)*9+v
def decode(idx):
    z,v=divmod(idx,9)
    cm,s=divmod(z,256)
    return cm,s,v
@cache
def d(idx):
    cm,s,v=decode(idx)
    z={encode(a,b,v):c for (a,b),c in K.d((cm,s)).items()}
    for i in range(10):
        w=K.M.wedge(1<<i,cm)
        if w:
            for (vv,),c in nil[i][v].items():K.M.add(z,encode(w[0],s,vv),w[1]*c)
    return z
def rank_int(columns):
    piv={}
    for raw in columns:
        u=dict(raw)
        while u:
            a=min(u)
            if a not in piv:
                piv[a]=u
                break
            v=piv[a];z=u[a];h=v[a]
            scale=gcd(z,h);h//=scale;z//=scale
            if h!=1:u={b:t*h for b,t in u.items()}
            for b,t in v.items():K.M.add(u,b,-t*z)
            if u:
                scale=gcd(*u.values())
                if scale>1:u={b:t//scale for b,t in u.items()}
    return len(piv)
def main():
    groups=defaultdict(list);raw=defaultdict(Counter)
    for cm in range(1024):
        q=cm.bit_count()
        for s in range(1,256,2):
            if s.bit_count()%2!=1:continue
            base=K.add(K.ce_w(cm),K.fw(s))
            for v in range(9):
                w=K.add(base,V[v])
                raw[q,-sum(w)//2][w]+=1
                if w==tuple(sorted(w,reverse=True)):groups[q,w].append(encode(cm,s,v))
    print('dominant blocks',len(groups),'states',sum(map(len,groups.values())),flush=True)
    rank={};h=defaultdict(Counter)
    for (q,w),ids in groups.items():
        for i in ids:
            dd={}
            for a,k in d(i).items():
                for b,z in d(a).items():K.M.add(dd,b,z*k)
            assert not dd
        rank[q,w]=rank_int(d(i) for i in ids)
    for (q,w),ids in groups.items():
        n=len(ids)-rank[q,w]-rank.get((q-1,w),0)
        assert n>=0
        if n:
            for u in set(permutations(w)):h[q,-sum(w)//2][u]=n
    upper=resolution(1);irreps=[];raw_total=0
    for (q,j),ch in h.items():
        for w in ch:
            if w!=tuple(sorted(w,reverse=True)):continue
            n=sum(sg*ch[K.add(w,u)] for sg,u in K.denom4)
            assert 0<=n<=upper[q,w],(q,w,n,upper[q,w])
            if n:irreps.append((q,j,w,n))
        raw_total+=sum(ch.values())
    data=K.inspect(raw,h,16)
    print('exact CE total',raw_total,'isotypes',len(irreps),flush=True)
    for rec in data:
        print(rec['t'],'positive',rec['positive'],'pure',[(a,b,c) for a,b,c,_,_ in rec['zero']],'punct',rec['punctured'],flush=True)
    (K.root/'soft-vector-kernel-ce.json').write_text(json.dumps(dict(windows=data,irreps=irreps,total_dim=raw_total),indent=1))
if __name__=='__main__':main()
