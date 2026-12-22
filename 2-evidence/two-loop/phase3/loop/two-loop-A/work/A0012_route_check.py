"""Explicit label assignments, identities of commuting propagator monomials,
and independent integer species transfer matrices to audit both route censuses.
"""
from A0012_ordinary_routes import P,G,comps,FP,ordinary,insert
from pathlib import Path
from functools import cache
from itertools import product
from collections import Counter
from time import perf_counter
import numpy as np
import json
@cache
def end(spec,x):
    N=np.zeros(tuple(len(s) for s in spec),dtype=np.int64)
    for k in product(*(range(len(s)) for s in spec)):
        f=tuple(s[j] for s,j in zip(spec,k))
        if spec==P*0:raise ValueError()
        if spec==(P,P,P):v=ordinary(f,x) is not None
        else:
            g=[i for i in f if i in G];p=next(i for i in f if i in P);v=FP(*g,insert(p,x))
        N[k]=int(bool(v))
    return N
@cache
def chain(s,vertices):
    A=np.eye(len(s),dtype=np.int64)
    for dat in vertices:
        m=[[bool(ordinary((i,j),dat)) if s==P else FP(i,j,dat) for j in s] for i in s]
        A=A@np.array(m,dtype=np.int64)
    return A
def runrow(hcs):
    h,c,s=hcs;n=sum(hcs);fields='H'*h+'C'*c+'S'*s;full=(1<<n)-1
    dat=[tuple(sum(fields[i]==j for i in range(n) if z>>i&1) for j in P) for z in range(1<<n)]
    raw=Counter();keys={}
    for t in range(n+1):
        for ln in comps(t):
            for a in product(range(t+2),repeat=n):
                blocks=[0]*(t+2)
                for i,j in enumerate(a):blocks[j]|=1<<i
                if not all(blocks[2:]):continue
                L,R=blocks[:2];paths=[];k=2;route=[]
                for x,v in enumerate(ln):
                    w=blocks[k:k+v];paths.append(tuple(dat[z] for z in w));k+=v
                    cut=L if x==2 else 0;states=[cut]
                    for z in w:cut|=z;states.append(cut)
                    route.append(tuple(sorted(0 if j==full else j for j in states)))
                num=[]
                for spec in ((P,P,P),(P,G,G),(G,P,G),(G,G,P)):
                    m=[chain(z,path) for z,path in zip(spec,paths)]
                    q=int(np.einsum('abc,ad,be,cf,def->',end(spec,dat[L]),*m,end(spec,dat[R])))
                    num.append(q)
                raw[t+3,'P']+=num[0];raw[t+3,'F']+=num[1]
                item=(t+3,tuple(route));flag=sum(1<<j for j,v in enumerate(num) if v)
                keys[item]=keys.get(item,0)|flag
    distinct=Counter()
    for (e,route),flag in keys.items():
        for j,v in enumerate((flag&1,flag&2,flag&14,flag)):distinct[e,j]+=bool(v)
    return raw,distinct,len(keys)
def main():
    t=perf_counter();r=Path(__file__).parent
    a=json.loads((r/'A0012-ordinary-routes.json').read_bytes())['routes']
    b=json.loads((r/'A0012-ordinary-species.json').read_bytes())['census']
    cases=total=0
    for n in range(5):
        for x in comps(n):
            k=','.join(map(str,x));raw,di,z=runrow(x);total+=z
            A={q[0]:q[1:] for q in a.get(k,[])};B={q[0]:q[1:] for q in b.get(k,[])}
            for e in range(3,n+4):
                assert A.get(e,[0]*4)==[di[e,j] for j in range(4)],(k,e,A,di)
                assert B.get(e,[0,0])==[raw[e,p] for p in ('P','F')],(k,e,B,raw)
            cases+=1
    print(json.dumps(dict(histograms=cases,distinct_monomials_before_species=total,matched='all four route columns and both numerator counts for total external valence zero through four',seconds=perf_counter()-t),indent=2))
if __name__=='__main__':main()

