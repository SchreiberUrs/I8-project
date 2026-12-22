"""Relaxed four-hard soft-symbol kernel at determinantal momentum rank cuts."""
from collections import defaultdict
from functools import cache
from itertools import combinations,product
from math import comb,factorial,prod,lcm
from pathlib import Path
from time import perf_counter
import json,sys
import physical_gravitino_cut
import numpy as np
from flint import fmpz_mat
from A0012_physical_spin11 import primitive,primes
from A0013_pole_dimensions import weights
from A0013_angular_transfer import controls
from A0020_fourdim import parts,zc
from A0020_soft_hard_counts import CASES

SH=[q[::-1] for d in range(5,13) for q in parts(d) if 5<=len(q)<=8]
@cache
def label(shape,c):
    if len(shape)>=sum(c):return 0
    h=[0]*22;h[0]=1
    for v in c:
        for i in range(v,22):h[i]+=h[i-v]
    for i in range(21,0,-1):h[i]-=h[i-1]
    return int(fmpz_mat([[h[x-i+j] if x-i+j>=0 else 0 for j in range(len(shape))] for i,x in enumerate(shape)]).det())
def conv(a,b,p):
    w=np.zeros_like(a)
    for i in range(len(a)):w[i:]+=a[i]*b[:len(b)-i]
    return w%p
def terms():
    output=[]
    for ix,(a,c,s) in enumerate(CASES):
        for z in product(parts(4),parts(a),parts(c),parts(s)):
            cyc=tuple(sorted(sum(z,())))
            output.append((ix,z,cyc,(-1)**(s-len(z[-1])),prod(zc(x) for x in z),s))
    return output
def calc(N,M,p,twist):
    rt=np.array([pow(primitive(N,p),i,p) for i in range(N)],dtype=np.int64)
    rz=np.array([pow(primitive(M,p),i,p) for i in range(M)],dtype=np.int64) if M>1 else np.ones(1,dtype=np.int64)
    grid=np.array([(*x,z) for x in combinations(range(1,(N+1)//2),4) for z in range((M+1)//2)],dtype=np.int16)
    ts=terms();A=np.array([[label(q,row[2])%p for q in SH] for row in ts],dtype=np.int64)
    sums=np.zeros_like(A);sps=np.array([v[-1] for v in ts]);sizes=np.array(list(map(sum,SH)))
    for off in range(0,len(grid),384):
        controls();v=grid[off:off+384].astype(np.int64).T;X,z=v[:4],v[-1];b=len(z)
        wt=(1+(z!=0)).astype(np.int64)
        for i,x in enumerate(X):
            for y in [x]+[x+a for a in X[:i]]+[x-a for a in X[:i]]:wt=wt*(1-rt[y%N])%p*(1-rt[-y%N])%p
        ex=np.vstack((np.zeros(b,dtype=np.int64),X,-X))
        zero=np.zeros((8,b),dtype=np.int64);one=zero.copy();one[0]=1;letters={}
        for k in range(1,6):
            T=rt[k*ex%N]*((-1)**k if twist else 1)%p
            B=np.vstack((np.ones(b,dtype=np.int64),np.full(b,(-1)**k,dtype=np.int64))) if twist else np.vstack((rz[k*z%M],rz[-k*z%M]))
            ev=np.vstack((T,B));V=ev.sum(axis=0)%p;E=weights(ev,3,p)
            sp=np.full(b,0 if k%2 else 2*(-1)**(k//2),dtype=np.int64) if twist else (rz[k*z*pow(2,-1,M)%M]+rz[-k*z*pow(2,-1,M)%M])%p
            for x in X:
                y=k*x*pow(2,-1,N);sp=sp*(rt[y%N]+rt[-y%N])%p
            H=(V*V-E[2]-1)%p;C=E[3]
            lists=[[1,0,-1],[H,-V,-H,V],[C,-E[2],V-C,E[2]-1,-V,1],[(V-1)*sp%p,-V*sp%p,sp]]
            for iz,co in enumerate(lists):
                u=zero.copy()
                for j,a in enumerate(co):
                    if j*k<8:u[j*k]=np.asarray(a)%p
                letters[iz,k]=u
            if k==1:EE=weights(T,9,p)
        @cache
        def det(rows,cols):
            if not rows:return np.ones(b,dtype=np.int64)
            out=np.zeros(b,dtype=np.int64)
            for j,c in enumerate(cols):
                x=rows[0]+c
                if 0<=x<=9:out+=(-1)**j*(EE[x]*det(rows[1:],cols[:j]+cols[j+1:])%p)
            return out%p
        sch=[]
        for q in SH:
            tr=tuple(sum(a>=i for a in q) for i in range(1,q[0]+1))
            sch.append(det(tuple(a-i for i,a in enumerate(tr)),tuple(range(len(tr))))*wt%p)
        sch=np.asarray(sch);det.cache_clear()
        @cache
        def num(ops):
            if not ops:return one
            return conv(num(ops[:-1]),letters[ops[-1]],p)
        Z=np.asarray([num(tuple((i,k) for i,part in enumerate(row[1]) for k in part)) for row in ts])
        for s in (0,2,4):
            tix=np.where(sps==s)[0]
            for d in range(5,13-s//2):
                ix=np.where(sizes==d)[0]
                if len(ix):sums[np.ix_(tix,ix)]+=(Z[tix,12-s//2-d]@sch[ix].T)%p
        num.cache_clear()
    sums=sums%p*A%p
    R=np.zeros((len(CASES),4),dtype=np.int64)
    for i,(ix,z,cyc,sg,den,s) in enumerate(ts):
        w=sg*pow(den,-1,p)%p
        for m in range(4,8):
            R[ix,m-4]+=int(sums[i,[len(y)>m for y in SH]].sum())*w%p
    return R%p*pow(N**4*M,-1,p)%p
def main():
    twist=int(sys.argv[1]);st=perf_counter();N=33;M=1 if twist else 13
    lim=sum(748**sum(v)*comb(9*(3+sum(v))+12,12) for v in CASES)
    R=np.zeros((len(CASES),4),dtype=object);mod=1;log=[]
    for p in primes(lcm(N,M)):
        t=perf_counter();a=calc(N,M,p,twist)
        R+=mod*((a.astype(object)-R)*pow(mod,-1,p)%p);mod*=p;log.append([p,perf_counter()-t])
        if mod>2*lim:break
    for ix in np.ndindex(R.shape):
        if 2*R[ix]>mod:R[ix]-=mod
        assert abs(R[ix])<=lim
    n2=N+2;m2=1 if twist else 17;pp=next(primes(lcm(n2,m2)))
    assert np.array_equal(R%pp,calc(n2,m2,pp,twist))
    by={n:[sum(int(row[i]) for x,row in zip(CASES,R) if sum(x)==n-4) for i in range(4)] for n in range(4,10)}
    print(json.dumps(dict(twist=twist,grid=[N,M],second=[n2,m2,pp],bound=str(lim),modulus=str(mod),primes_seconds=log,
        ranks=[4,5,6,7],rows=[[*x,*map(int,v)] for x,v in zip(CASES,R)],by_grade=by,seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()
