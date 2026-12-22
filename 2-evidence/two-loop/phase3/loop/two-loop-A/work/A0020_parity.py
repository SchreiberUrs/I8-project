"""Twined internal multiplicities for four-dimensional self-dual sectors."""
from functools import cache
from itertools import combinations,permutations
from math import lcm
from time import perf_counter
import json
import physical_gravitino_cut
import numpy as np
from A0012_physical_spin11 import primitive,primes
from A0013_pole_dimensions import sym
from A0020_spin_factors import conjugate,char
from A0020_gale_price_rank import load
from A0013_angular_transfer import controls
def calc(keys,N,M,p,flip):
    rt=np.array([pow(primitive(N,p),i,p) for i in range(N)],dtype=np.int64)
    rz=np.array([pow(primitive(M,p),i,p) for i in range(M)],dtype=np.int64) if M>1 else np.ones(1,dtype=np.int64)
    grid=np.array([(*xy,z) for xy in combinations(range(1,(N+1)//2),2) for z in range((M+1)//2)],dtype=np.int64).T
    x,y,z=grid;b=len(x);v=rt[np.array([0*x,x+y,x-y,-x+y,-x-y])%N];s=rt[np.array([x,-x,y,-y])%N]
    we=(1+(z!=0)).astype(np.int64)
    for u in (2*x,2*y,x+y,x-y):we=we*(1-rt[u%N])%p*(1-rt[-u%N])%p
    if flip:
        a=s*s%p;ai=a[[1,0,3,2]];factor=np.ones(b,dtype=np.int64)
        for u,w in zip(s,s[[1,0,3,2]]):factor=factor*(u+w)%p
    else:
        Y=s*rz[z]%p;Yi=s[[1,0,3,2]]*rz[-z]%p
        a=(-Y*Y)%p;ai=(-Yi*Yi)%p;factor=np.ones(b,dtype=np.int64)
        for u,w in zip(Y,Yi):factor=factor*(u-w)%p
    chi=np.vstack((a,ai));hh=sym(chi,13,p);ho=sym(np.vstack((chi,np.ones(b,dtype=np.int64))),13,p)
    ht=sym(v,15,p);vc=char(np.vstack((ht,np.full((1,b),p,dtype=np.int64))))
    @cache
    def folded(mu):
        r=len(mu);la=conjugate(mu)+(0,)*8;part=tuple(la[i]-(r+1)//2 for i in range(4))
        part=tuple(u for u in part if u);n=len(part);ans=np.zeros(b,dtype=np.int64)
        vals=hh if r%2 else ho
        for pr in permutations(range(n)):
            z2=np.ones(b,dtype=np.int64)
            for i,idx in enumerate(pr):
                d=part[i]-i+idx;other=part[i]-i-idx-(0 if r%2 else 2)
                aa=vals[d] if d>=0 else 0;bb=vals[other] if other>=0 else 0
                z2=z2*((aa+bb) if r%2 else (aa-bb))%p
            ans+=(-1)**sum(x>y for i,y in enumerate(pr) for x in pr[:i])*z2
        ans%=p
        if r%2:ans=ans*factor%p*(pow(2,-1,p) if n else 1)%p
        return ans
    out=[]
    for mu,nu in keys:
        zz=(folded(mu)*vc(nu)%p)*we%p
        out.append(int(zz.sum())*((-1)**sum(nu) if flip else 1)%p*pow(N*N*M,-1,p)%p)
    return np.array(out,dtype=np.int64)
def main():
    st=perf_counter();g=load('A0020-gale-rank');f={(tuple(mu),tuple(nu)):(c,d,b) for mu,nu,c,d,b in load('A0020-spin-factors')['rows']}
    keys=sorted({(tuple(mu),tuple(nu)) for n,j,m,mu,nu,*_ in g['rows'] if 2*m==12-j and mu==[8-v for v in reversed(mu)]})
    B=max(f[k][0] for k in keys);res=[];logs=[]
    for flip in (0,1):
        N=31;M=1 if flip else 29;q=1;R=np.zeros(len(keys),dtype=object);used=[]
        for p in primes(lcm(N,M)):
            ts=perf_counter();u=calc(keys,N,M,p,flip);R+=q*((u.astype(object)-R)*pow(q,-1,p)%p);q*=p;used.append([p,perf_counter()-ts])
            if q>2*B:break
        for i in range(len(R)):
            if 2*R[i]>q:R[i]-=q
            u=f[keys[i]][0];assert abs(R[i])<=u and not (R[i]-u)%2,(keys[i],u,R[i])
        n2=N+2;m2=1 if flip else 31;pp=next(primes(lcm(n2,m2)));assert np.array_equal(R%pp,calc(keys,n2,m2,pp,flip))
        res.append(R);logs.append(dict(modulus=str(q),primes_seconds=used,second=[n2,m2,pp]))
    bound={k:min(f[k][2],(abs(int(a))+abs(int(b)))//2) for k,a,b in zip(keys,*res)}
    by={n:[0]*13 for n in range(4,10)}
    for n,j,m,mu,nu,old,rank,hyp,cc,tt,inv in g['rows']:
        k=tuple(mu),tuple(nu)
        fixed=2*m==12-j and mu==[8-v for v in reversed(mu)]
        by[n][j]+=rank*((inv+bound[k])//2 if fixed else inv)
    print(json.dumps(dict(trace_bounds=[[list(mu),list(nu),int(a),int(b),bound[mu,nu],f[mu,nu][2]] for (mu,nu),a,b in zip(keys,*res)],
        by_jet=by,by_grade={n:sum(v) for n,v in by.items()},runs=logs,seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()
