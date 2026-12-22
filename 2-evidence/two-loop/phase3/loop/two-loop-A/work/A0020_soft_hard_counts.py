"""Hilbert ceilings on a four-hard leading supersymmetric coefficient.

The n-4 independent soft jets retain species and statistics. The hard
polynomial after the weight-eight Ward factor has four conserving null
scalar arguments and full crossing symmetry.
"""
from itertools import combinations
from math import comb
from time import perf_counter
import json,sys
import physical_gravitino_cut
import numpy as np
from A0012_physical_spin11 import primitive,primes
from A0013_pole_dimensions import weights,sym
from A0013_angular_transfer import controls
from A0019_scalar_symmetry import graded_powers,shifted
from A0020_flag_counts import con
D=12
CASES=[(a,c,s) for a in range(6) for c in range(6-a) for s in range(0,6-a-c,2)]
def calculate(N,M,p,twist):
    rt=np.array([pow(primitive(N,p),i,p) for i in range(N)],dtype=np.int64)
    nr=np.array([pow(primitive(M,p),i,p) for i in range(M)],dtype=np.int64) if not twist else np.ones(1,dtype=np.int64)
    grid=np.array([(*x,z) for x in combinations(range(1,(N+1)//2),4) for z in range((M+1)//2)],dtype=np.int16)
    out=np.zeros((D+1,len(CASES)),dtype=np.int64)
    for off in range(0,len(grid),640):
        controls();v=grid[off:off+640].astype(np.int64).T;X,z=v[:4],v[-1];b=len(z)
        wt=(1+(z!=0)).astype(np.int64)
        for i,x in enumerate(X):
            for y in [x]+[x+a for a in X[:i]]+[x-a for a in X[:i]]:
                wt=wt*(1-rt[y%N])%p*(1-rt[-y%N])%p
        ex=np.vstack((np.zeros(b,dtype=np.int64),X,-X));letters=[{} for _ in range(4)]
        for k in range(1,6):
            n=D//k
            T=rt[k*ex%N]*((-1)**k if twist else 1)%p
            A=np.vstack((np.ones(b,dtype=np.int64),np.full(b,(-1)**k,dtype=np.int64))) if twist else np.vstack((nr[k*z%M],nr[-k*z%M]))
            ev=np.vstack((T,A));V=ev.sum(axis=0)%p;E=weights(ev,3,p);Et=weights(T,3,p);En=weights(A,2,p)
            h=sym(T,n+3,p);h1,h2,h3,h4,h5=[shifted(h,i,n) for i in range(1,6)]
            K=(h[:n+1]-h2)%p;H=(K*((V*V-E[2])%p)+h3*V-h[1:n+2]*V)%p;H[0]=(H[0]+Et[2])%p
            C=np.zeros_like(K)
            for j in range(1,4):
                for i in range(j+1):C+=(-1)**i*(h[i:i+n+1]*Et[j-i]%p)*En[3-j]
            C=(C-h2*E[3]+h3*E[2]-h4*V+h5)%p
            sp=np.full(b,0 if k%2 else 2*(-1)**(k//2),dtype=np.int64) if twist else (nr[k*z*pow(2,-1,M)%M]+nr[-k*z*pow(2,-1,M)%M])%p
            for x in X:
                l=k*x*pow(2,-1,N);sp=sp*(rt[l%N]+rt[-l%N])%p
            S=(((h[:n+1]-h1)*V+h2-h[1:n+2])%p)*sp*((-1)**(k+1))%p
            for t,w in zip(letters,(K,H,C,S)):t[k]=w
            if k==1:det=weights(T,9,p)
        K,H,C,S=[graded_powers(t,cap,p,D) for t,cap in zip(letters,(4,5,5,5))]
        A=K[4].copy()
        for j in range(1,10):A[j:]+=(-1)**j*det[j]*K[4,:D+1-j]
        A%=p
        fam={}
        for row,(a,c,s) in enumerate(CASES):
            if (c,s) not in fam:fam[c,s]=con(C[c],S[s],p)
            soft=con(H[a],fam[c,s],p)
            degree=D-s//2
            z2=soft[:degree+1]*A[degree::-1]%p
            out[:degree+1,row]+=(z2*wt%p).sum(axis=1)%p
    return out%p*pow(N**4*M,-1,p)%p
def main():
    mode=sys.argv[1];assert mode in ('connected','twist')
    twist=mode=='twist';N=33;M=1 if twist else 13
    limit=sum(748**sum(v)*comb(9*(4+sum(v))+D,D) for v in CASES)
    R=np.zeros((D+1,len(CASES)),dtype=object);mod=1;log=[];st=perf_counter()
    for p in primes(N*M):
        t=perf_counter();v=calculate(N,M,p,twist)
        R+=mod*((v.astype(object)-R)*pow(mod,-1,p)%p);mod*=p;log.append([p,perf_counter()-t])
        if mod>2*limit:break
    for ix in np.ndindex(R.shape):
        if 2*R[ix]>mod:R[ix]-=mod
        assert abs(R[ix])<=limit and (twist or R[ix]>=0)
    N1=N+2;M1=1 if twist else 17;pp=next(primes(N1*M1))
    assert np.array_equal(calculate(N1,M1,pp,twist),R%pp)
    total=R.sum(axis=0);levels={n:sum(int(z) for x,z in zip(CASES,total) if sum(x)==n-4) for n in range(4,10)}
    assert levels[4]==2
    print(json.dumps(dict(mode=mode,grid=[N,M],second=[N1,M1,pp],bound=str(limit),modulus=str(mod),primes_seconds=log,
         by_grade=levels,rows=[[*x,int(total[i]),list(map(int,R[:,i]))] for i,x in enumerate(CASES)],seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()
