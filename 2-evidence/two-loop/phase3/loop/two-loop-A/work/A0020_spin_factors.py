"""Internal Spin(5) x Spin(2) multiplicities and the paired reflection."""
from functools import cache
from itertools import combinations
from math import comb,lcm,prod
from fractions import Fraction
from time import perf_counter
import json,sys
import physical_gravitino_cut
import numpy as np
from A0012_physical_spin11 import primitive,primes
from A0013_pole_dimensions import weights
from A0013_angular_transfer import controls
from A0020_gale_terms import all_cases
def dims(shape,n):
    q=tuple(shape)+(0,)*(n-len(shape))
    return int(prod(Fraction(q[i]-q[j]+j-i,j-i) for i in range(n) for j in range(i+1,n)))
def conjugate(x):return tuple(sum(v>=i for v in x) for i in range(1,max(x,default=0)+1))
def char(e):
    p=int(e[-1,0]);e=e[:-1];b=e.shape[1]
    @cache
    def det(rows,cols):
        if not rows:return np.ones(b,dtype=np.int64)
        v=np.zeros(b,dtype=np.int64)
        for j,c in enumerate(cols):
            u=rows[0]+c
            if 0<=u<len(e):v+=(-1)**j*(e[u]*det(rows[1:],cols[:j]+cols[j+1:])%p)
        return v%p
    return lambda rev:det(tuple(v-i for i,v in enumerate(rev)),tuple(range(len(rev))))
def calc(keys,N,M,p,twist):
    rt=np.array([pow(primitive(N,p),x,p) for x in range(N)],dtype=np.int64)
    rz=np.array([pow(primitive(M,p),x,p) for x in range(M)],dtype=np.int64) if M>1 else np.ones(1,dtype=np.int64)
    x,y=np.array(list(combinations(range(1,(N+1)//2),2)),dtype=np.int64).T;b=len(x)
    z=np.arange((M+1)//2);zdim=len(z);we=np.ones(b,dtype=np.int64)
    for u in (2*x,2*y,x+y,x-y):we=we*(1-rt[u%N])%p*(1-rt[-u%N])%p
    f=rt[np.array([x,-x,y,-y])%N];v=rt[np.array([np.zeros(b,dtype=np.int64),x+y,x-y,-x+y,-x-y])%N]
    if twist:
        e=np.zeros((9,b),dtype=np.int64);e[::2]=weights(f*f%p,4,p)
    else:e=weights((f[:,None,:,None]*rz[np.array([z,-z])%M][None,:,None,:]%p).reshape(8,b*zdim),8,p)
    fch=char(np.vstack((e,np.full((1,b*zdim),p,dtype=np.int64))))
    ve=weights(v,5,p);vc=char(np.vstack((ve,np.full((1,b),p,dtype=np.int64))))
    @cache
    def fr(mu):
        u=fch(mu).reshape(b,zdim)
        return (u[:,0]+2*u[:,1:].sum(axis=1))%p*we%p
    @cache
    def vr(nu):
        # Use exterior Jacobi-Trudi on the vector char; the recursion is cheaper
        # with ordinary Jacobi-Trudi for long single rows.
        from A0013_pole_dimensions import sym
        if len(nu)<len(conjugate(nu)):
            hh=sym(v,15,p)
            return char(np.vstack((hh,np.full((1,b),p,dtype=np.int64))))(nu)
        return vc(conjugate(nu))
    return np.array([int((fr(mu)*vr(nu)%p).sum())*((-1)**sum(nu) if twist else 1)%p for mu,nu in keys],dtype=np.int64)*pow(N*N*M,-1,p)%p
def main():
    st=perf_counter();keys=sorted({(mu,nu) for n,j,m,mu,nu in all_cases()})
    B=max(dims(conjugate(mu),8)*dims(nu,5) for mu,nu in keys);out=[];logs=[]
    for twist in (False,True):
        N,M=29,1 if twist else 23;R=np.zeros(len(keys),dtype=object);q=1;log=[]
        for p in primes(lcm(N,M)):
            controls();ts=perf_counter();a=calc(keys,N,M,p,twist);R+=q*((a.astype(object)-R)*pow(q,-1,p)%p);q*=p;log.append([p,perf_counter()-ts])
            if q>2*B:break
        for i,x in enumerate(R):
            if 2*x>q:R[i]-=q
            assert abs(R[i])<=B
        n2=N+2;m2=1 if twist else M+6;p2=next(primes(lcm(n2,m2)))
        assert np.array_equal(R%p2,calc(keys,n2,m2,p2,twist))
        out.append(R);logs.append(dict(modulus=str(q),primes_seconds=log,second=[n2,m2,p2]))
    assert all(a>=abs(b) and not(a+b)%2 for a,b in zip(*out))
    print(json.dumps(dict(bound=str(B),grids=[[29,23],[29,1]],runs=logs,
        rows=[[list(mu),list(nu),int(a),int(b),int((a+b)//2)] for (mu,nu),a,b in zip(keys,*out)],seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()
