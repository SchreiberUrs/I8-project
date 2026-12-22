"""Exact orientation trace on crossed, uniform-weight four-plane body slots."""
from functools import cache
from itertools import product,permutations
from math import factorial
from time import perf_counter
import json
import physical_gravitino_cut
import numpy as np
from A0012_physical_spin11 import primitive,primes
from A0020_fourdim import parts,zc
from A0020_gale_price_rank import load
from A0013_angular_transfer import controls

def calc(cases,G,p):
    rt=np.array([pow(primitive(G,p),i,p) for i in range(G)],dtype=np.int64);out=np.zeros(len(cases),dtype=np.int64)
    for n in range(4,10):
        ids=[i for i,(nn,_,__) in enumerate(cases) if n==nn]
        if not ids:continue
        for cyc in parts(n):
            num=sum(k%2==0 for k in cyc);grid=list(product(range(G),repeat=num));b=len(grid)
            coords=np.array(grid,dtype=np.int64).T if num else np.empty((0,1),dtype=np.int64)
            hh=np.zeros((13,b),dtype=np.int64);hh[0]=1;ix=0
            for k in cyc:
                if k%2:
                    sign=1 if n%2 else (-1)**k
                    for j in range(k,13):hh[j]=(hh[j]+sign*hh[j-k])%p
                else:
                    a=k//2;sign=1 if n%2 else (-1)**a
                    for f in (1,-1):
                        v=sign*rt[f*coords[ix]%G]
                        for j in range(a,13):hh[j]=(hh[j]+v*hh[j-a])%p
                    ix+=1
            if n%2:
                for j in range(12,0,-1):hh[j]=(hh[j]-hh[j-1])%p
            else:
                for j in range(1,13):hh[j]=(hh[j]+hh[j-1])%p
            for i in ids:
                _,mu,shape=cases[i];k=len(shape);summ=np.zeros(b,dtype=np.int64)
                for perm in permutations(range(k)):
                    v=np.ones(b,dtype=np.int64)
                    for j,l in enumerate(perm):
                        ai=shape[j]-j+l;bi=shape[j]-j-l-(0 if n%2 else 2)
                        v=(v*((hh[ai] if ai>=0 else 0)+(1 if n%2 else -1)*(hh[bi] if bi>=0 else 0)))%p
                    summ+=(-1)**sum(u>x for j,x in enumerate(perm) for u in perm[:j])*v
                scale=(2 if n%2 and k else 1)*zc(cyc)*b
                out[i]=(int(out[i])+int((summ%p).sum())*pow(scale,-1,p))%p
    return out
def main():
    st=perf_counter();controls();old=load('A0020-gale-rank');par=load('A0020-parity')
    it={(tuple(mu),tuple(nu)):v for mu,nu,c,d,v,s in par['trace_bounds']}
    cases=[];info=[]
    for n,j,m,mu,nu,allc,L,_,c,d,I in old['rows']:
        if j or m!=6 or mu!=[8-v for v in reversed(mu)]:continue
        g=(10,10,*mu,-2,-2);sh=tuple(i-4 for i in g[:n//2] if i>4)
        cases.append((n,tuple(mu),sh));info.append((L,I,it[tuple(mu),()]))
    B=max(x[0] for x in info);q=1;R=np.zeros(len(cases),dtype=object);logs=[]
    for p in primes(13):
        t=perf_counter();z=calc(cases,13,p);R+=q*((z.astype(object)-R)*pow(q,-1,p)%p);q*=p;logs.append([p,perf_counter()-t])
        if q>2*B:break
    for i in range(len(R)):
        if 2*R[i]>q:R[i]-=q
        l=info[i][0];assert abs(R[i])<=l and not (l-R[i])%2,(cases[i],l,R[i])
    p2=next(primes(17));assert np.array_equal(R%p2,calc(cases,17,p2))
    by={n:list(v) for n,v in par['by_jet'].items()};checks=[]
    for (n,mu,sh),(L,I,t),z in zip(cases,info,R):
        invol=int(z);oldcap=L*((I+t)//2);new=min(oldcap,(L*I+abs(invol)*t)//2)
        by[str(n)][0]+=new-oldcap;checks.append([n,mu,L,invol,I,t,oldcap,new])
    print(json.dumps(dict(by_jet=by,by_grade={n:sum(v) for n,v in by.items()},rows=checks,
        bound=B,modulus=str(q),primes_seconds=logs,second=[17,p2],seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()
