"""Positive even normal-spin multiplicities on the stationary eight-plane."""
from itertools import product
from math import comb,lcm
from time import perf_counter
import json,sys
import physical_gravitino_cut
import numpy as np
from A0012_physical_spin11 import primitive,primes
from A0013_pole_dimensions import weights,sym
from A0013_angular_transfer import controls
from A0019_scalar_symmetry import graded_powers,shifted
from A0020_flag_counts import factor,con
from A0020_soft_hard_counts import CASES,D

def calculate(N,M,p,flip):
    rank,pts,tw,tv,ts=factor(8,flip,N,p)
    root=np.array([pow(primitive(M,p),i,p) for i in range(M)],dtype=np.int64)
    grid=np.array([(*x,z) for x in pts for z in range(-1,(M+1)//2)],dtype=np.int16)
    out=np.zeros((D+1,len(CASES)),dtype=np.int64)
    for off in range(0,len(grid),500):
        controls();v=grid[off:off+500].astype(np.int64).T;X,z=v[:-1],v[-1];b=len(z)
        pi=z==-1;ax=np.maximum(z,0)
        # 2*sum positive even multiplicities = 2*a1-a0+character(pi).
        wt=tw(X)*np.where(pi,M,(1+(z!=0).astype(int))*(root[ax]+root[-ax]-1))%p
        letters=[{} for _ in range(4)]
        for k in range(1,6):
            n=D//k
            T=tv(X,k)
            plus=np.where(pi,(-1)**k,root[k*ax%M]);minus=np.where(pi,(-1)**k,root[-k*ax%M])
            B=np.vstack((np.ones(b,dtype=np.int64),plus,minus))*((-1)**k if flip else 1)%p
            ev=np.vstack((T,B));V=ev.sum(axis=0)%p;E=weights(ev,3,p);Et=weights(T,3,p);Eb=weights(B,3,p)
            h=sym(T,n+3,p);h1,h2,h3,h4,h5=[shifted(h,i,n) for i in range(1,6)]
            K=(h[:n+1]-h2)%p
            H=(K*((V*V-E[2])%p)+h3*V-h[1:n+2]*V)%p;H[0]=(H[0]+Et[2])%p
            C=np.zeros_like(K)
            for j in range(4):
                for i in range(j+1):C+=(-1)**i*(h[i:i+n+1]*Et[j-i]%p)*Eb[3-j]
            C=(C-h2*E[3]+h3*E[2]-h4*V+h5)%p
            ly=k*ax*pow(2,-1,M)%M
            if flip:
                spin=np.where(pi,4*(-1)**(k//2),2*(root[ly]+root[-ly])) if not k%2 else np.zeros(b,dtype=np.int64)
            else:
                spin=np.where(pi,0 if k%2 else 2*(-1)**(k//2),root[ly]+root[-ly])
            spin=spin*ts(X,k)%p
            S=(((h[:n+1]-h1)*V+h2-h[1:n+2])%p)*spin*((-1)**(k+1))%p
            for t,w in zip(letters,(K,H,C,S)):t[k]=w
            if k==1:det=weights(T,8,p)
        K,H,C,S=[graded_powers(t,cap,p,D) for t,cap in zip(letters,(4,5,5,5))]
        A=K[4].copy()
        for j in range(1,9):A[j:]+=(-1)**j*det[j]*K[4,:D+1-j]
        A%=p;family={}
        for row,(a,c,s) in enumerate(CASES):
            if (c,s) not in family:family[c,s]=con(C[c],S[s],p)
            soft=con(H[a],family[c,s],p);degree=D-s//2
            z2=soft[:degree+1]*A[degree::-1]%p
            out[:degree+1,row]+=(z2*wt%p).sum(axis=1)%p
    return out%p*pow(2*N**rank*M,-1,p)%p
def main():
    flip=int(sys.argv[1]);assert flip in (0,1);N=33;M=15
    limit=sum(748**sum(v)*comb(8*(4+sum(v))+D,D) for v in CASES)
    R=np.zeros((D+1,len(CASES)),dtype=object);mod=1;log=[];st=perf_counter()
    for p in primes(lcm(N,M)):
        t=perf_counter();v=calculate(N,M,p,flip)
        R+=mod*((v.astype(object)-R)*pow(mod,-1,p)%p);mod*=p;log.append([p,perf_counter()-t])
        if mod>2*limit:break
    for ix in np.ndindex(R.shape):
        if 2*R[ix]>mod:R[ix]-=mod
        assert abs(R[ix])<=limit and (flip or R[ix]>=0)
    N1=N+2;M1=17;pp=next(primes(lcm(N1,M1)))
    assert np.array_equal(calculate(N1,M1,pp,flip),R%pp)
    total=R.sum(axis=0);levels={n:sum(int(z) for x,z in zip(CASES,total) if sum(x)==n-4) for n in range(4,10)}
    assert levels[4]==0
    print(json.dumps(dict(flip=flip,grid=[N,M],second=[N1,M1,pp],bound=str(limit),modulus=str(mod),primes_seconds=log,
         by_grade=levels,rows=[[*x,int(total[i]),list(map(int,R[:,i]))] for i,x in enumerate(CASES)],seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()
