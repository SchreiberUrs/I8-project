"""Crossed four-dimensional Ward flag, with horizontal transverse Taylor tests."""
from collections import Counter,defaultdict
from functools import cache
from itertools import combinations
from math import comb,factorial,prod,lcm
from pathlib import Path
from time import perf_counter
import json,sys
import physical_gravitino_cut
import numpy as np
from A0012_physical_spin11 import primitive,primes
from A0013_pole_dimensions import sym,weights
from A0013_angular_transfer import controls
ROOT=Path(__file__).resolve().parent
def parts(n,k=1):
    if not n:yield ();return
    for i in range(k,n+1):
        for s in parts(n-i,i):yield (i,)+s
def zc(c):return prod(k**v*factorial(v) for k,v in Counter(c).items())
def read():
    out=defaultdict(dict)
    for ln in (ROOT/'A0020-crossing-table.txt').read_text().splitlines():
        a,b,c,d,v=ln.split();n,m,mask=int(a),int(b),int(d);h=n-2
        e=[i for i in range(12+h) if mask>>i&1]
        shape=tuple(v-i for i,v in reversed(list(enumerate(e))))
        assert len(shape)==h and shape[0]==shape[1]
        mu=tuple(x+4-m for x in shape[2:])
        out[n,12-shape[0],m,mu][tuple(map(int,c))]=int(v)
    return sorted(out),out
def conv(a,b,p):
    w=np.zeros_like(a)
    for j in range(len(a)):w[j:]+=a[j]*b[:len(b)-j]
    return w%p
def calculate(keys,table,N,M,p,max_rank=0):
    rt=np.array([pow(primitive(N,p),x,p) for x in range(N)],dtype=np.int64)
    rz=np.array([pow(primitive(M,p),x,p) for x in range(M)],dtype=np.int64)
    grid=np.array(list(combinations(range(1,(N+1)//2),2)),dtype=np.int64).T
    x,y=grid;b=len(x);zm=(M+1)//2;z=np.arange(zm)
    we=np.ones(b,dtype=np.int64)
    for u in (2*x,2*y,x+y,x-y):we=we*(1-rt[u%N])%p*(1-rt[-u%N])%p
    sp=rt[np.array([x,-x,y,-y])%N]
    V0=np.array([np.zeros(b,dtype=np.int64),x+y,x-y,-x+y,-x-y])
    F=(sp[:,None,:,None]*rz[np.array([z,-z])%M][None,:,None,:]%p).reshape(8,b*zm)
    e=weights(F,8,p)
    @cache
    def det(rows,cols):
        if not rows:return np.ones(b*zm,dtype=np.int64)
        d=rows[0];t=np.zeros(b*zm,dtype=np.int64)
        for j,c in enumerate(cols):
            u=d+c
            if 0<=u<=8:t+=(-1)**j*(e[u]*det(rows[1:],cols[:j]+cols[j+1:])%p)
        return t%p
    @cache
    def internal(mu):
        ix=tuple(range(len(mu)));v=det(tuple(a-i for i,a in enumerate(mu)),ix).reshape(b,zm)
        return (v[:,0]+2*v[:,1:].sum(axis=1))%p*we%p*pow(N*N*M,-1,p)%p
    # Polynomial momentum jets in the standard representation of the spectator labels.
    standard={}
    zero=np.zeros((13,b),dtype=np.int64);zero[0]=1
    hs={}
    for k in range(1,10):
        hs[k]=zero.copy();hs[k][::k]=sym(rt[k*V0%N],12//k,p)
    vchar=weights(rt[V0%N],5,p)
    num=zero.copy()
    for k in range(1,6):num[k]=(-1)**k*vchar[k]%p
    @cache
    def beta(c):
        if len(c)==0:return zero
        a=num
        for k in c:a=conv(a,hs[k],p)
        return a
    # Restriction to at most max_rank independent normal momentum directions.
    # Cauchy's determinantal character keeps partitions with that row count.
    complete=sym(rt[V0%N],16,p)
    @cache
    def tr_schur(shape):
        from itertools import permutations
        if not shape:return np.ones(b,dtype=np.int64)
        u=np.zeros(b,dtype=np.int64);l=len(shape)
        for perm in permutations(range(l)):
            ds=[a-i+v for i,(a,v) in enumerate(zip(shape,perm))]
            if min(ds)<0:continue
            v=np.ones(b,dtype=np.int64)
            for f in ds:v=v*complete[f]%p
            sign=(-1)**sum(y>x for i,x in enumerate(perm) for y in perm[:i])
            u+=sign*v
        return u%p
    @cache
    def label_schur(shape,c):
        from flint import fmpz_mat
        if not shape:return 1
        if len(shape)>max(0,sum(c)-1):return 0
        hh=[0]*17;hh[0]=1
        for u in c:
            for j in range(u,17):hh[j]+=hh[j-u]
        for j in range(16,0,-1):hh[j]-=hh[j-1]
        return int(fmpz_mat([[hh[d-i+j] if d-i+j>=0 else 0 for j in range(len(shape))] for i,d in enumerate(shape)]).det())
    @cache
    def ranked_beta(j,c):
        if not max_rank:return beta(c)[j]
        a=np.zeros(b,dtype=np.int64)
        for part in parts(j):
            shape=part[::-1]
            if len(shape)<=max_rank:a+=tr_schur(shape)*label_schur(shape,c)
        return a%p
    @cache
    def normal(mu,j,c):
        return int(np.sum(internal(mu)*ranked_beta(j,c)%p))%p
    res=np.zeros((len(keys),2),dtype=np.int64)
    for ix,key in enumerate(keys):
        if ix%75==0:controls()
        n,j,m,mu=key;tr=table[key]
        if n==4 and j:continue
        def trace(c):
            return tr.get(c,0)*(-1)**(m*(n-len(c)))
        for c in parts(n):
            res[ix,0]=(int(res[ix,0])+trace(c)*normal(mu,j,c)*pow(zc(c),-1,p))%p
        for a in parts(4):
            for v in parts(n-4):
                c=tuple(sorted(a+v))
                res[ix,1]=(int(res[ix,1])+trace(c)*normal(mu,j,v)*pow(zc(a)*zc(v),-1,p))%p
    return res
def main():
    k,t=read();st=perf_counter();N,M=29,23;rank=int(sys.argv[1]) if len(sys.argv)>1 else 0
    # Upper bound on a complete product before any rotation, Bose or Ward projection.
    bounds=[]
    for n,j,m,mu in k:
        iddim=t[n,j,m,mu][(1,)*n]
        sh=list(map(sum,zip(*[[int(a>=i) for i in range(1,9)] for a in mu]))) if mu else [0]*8
        from fractions import Fraction
        ir=prod(Fraction(sh[a]-sh[b]+b-a,b-a) for a in range(8) for b in range(a+1,8))
        assert ir.denominator==1
        bounds.append(iddim*int(ir)*comb(5*(n-1)+j-1,j))
    lim=max(bounds);R=np.zeros((len(k),2),dtype=object);q=1;log=[]
    for p in primes(lcm(N,M)):
        ts=perf_counter();v=calculate(k,t,N,M,p,rank)
        R+=q*((v.astype(object)-R)*pow(q,-1,p)%p);q*=p;log.append([p,perf_counter()-ts])
        if q>2*lim:break
    assert all(0<=u<=bounds[i] for i,row in enumerate(R) for u in row)
    n2,m2=31,29;p2=next(primes(lcm(n2,m2)))
    assert np.array_equal(R%p2,calculate(k,t,n2,m2,p2,rank))
    rows=[];total={n:[0]*13 for n in range(4,10)};unrestricted={n:[0]*13 for n in range(4,10)}
    for (n,j,m,mu),(a,b) in zip(k,R):
        d=12-j;comp=tuple(8-v for v in reversed(mu))
        if 2*m==d and mu<comp:continue
        a,b=int(a),int(b)
        rows.append([n,j,m,list(mu),a,b]);total[n][j]+=min(a,b);unrestricted[n][j]+=a
    print(json.dumps(dict(grid=[N,M],second=[n2,m2,p2],bound=str(lim),modulus=str(q),primes_seconds=log,
        rows=rows,by_transverse_jet=total,full_permutation_only=unrestricted,
        by_grade={n:sum(v) for n,v in total.items()},**({'transverse_rank':rank} if rank else {}),seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()
