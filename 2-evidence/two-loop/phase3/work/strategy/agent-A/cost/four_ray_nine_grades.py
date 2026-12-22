"""Direct nine-grade Ward tests on four-ray rank-three fixtures.

Within a packet all spinor columns and the signed metric are identical.
There are exactly five residual coordinates, the direct sum of the
zero-sum label spaces of the packets. Only the classical witness uses them.
"""
from functools import cache
from itertools import combinations,permutations,product
from math import prod
from random import Random
from time import perf_counter
import numpy as np
from cyclic_nine_grades import nmod_mat,dimension,seed_table,draw,COST,check_stop
from flint import fmpz_mat

def parts(n,ceiling=None):
    if not n:yield ();return
    for i in range(min(n,ceiling or n),0,-1):
        for x in parts(n-i,i):yield (i,)+x

@cache
def symmetric(n,p):
    perm=list(permutations(range(n)));reps={}
    for shape in parts(n):
        boxes=[(i,j) for i,row in enumerate(shape) for j in range(row)]
        tabs=[]
        for z in perm:
            ix=dict(zip(boxes,z))
            if any(ix[t]>=ix[u] for t in boxes for u in ((t[0]+1,t[1]),(t[0],t[1]+1)) if u in ix):continue
            tabs.append(tuple(sorted(boxes,key=ix.get)))
        d=len(tabs);tx={t:i for i,t in enumerate(tabs)};gens=[]
        for a in range(n-1):
            g=np.zeros((d,d),np.int64)
            for j,t in enumerate(tabs):
                k=(t[a+1][1]-t[a+1][0])-(t[a][1]-t[a][0])
                c=pow(k,-1,p);g[j,j]=c;u=list(t);u[a],u[a+1]=u[a+1],u[a];u=tuple(u)
                if u in tx:g[tx[u],j]=(1+c)%p
            assert np.array_equal(g@g%p,np.eye(d,dtype=np.int64));gens.append(g)
        group={perm[0]:np.eye(d,dtype=np.int64)};queue=[perm[0]]
        for u in queue:
            for a,g in enumerate(gens):
                v=list(u);v[a],v[a+1]=v[a+1],v[a];v=tuple(v)
                if v not in group:group[v]=group[u]@g%p;queue.append(v)
        reps[shape]=np.array([group[u] for u in perm])
    assert sum(x.shape[1]**2 for x in reps.values())==len(perm)
    return perm,reps

def cycles(z):
    remaining=set(z);out=[]
    while remaining:
        i=min(remaining);j=i;k=0
        while j in remaining:remaining.remove(j);j=z[j];k+=1
        out.append(k)
    return out

@cache
def atlas(groups,p):
    assert len(groups)==4 and sum(groups)==9 and all(g>0 for g in groups)
    gs=[symmetric(n,p) for n in groups];ix=list(product(*(range(len(a)) for a,b in gs)))
    pp=[];cys=[]
    for inds in ix:
        total=[];ofs=0;cy=[]
        for a,(pm,rs) in zip(inds,gs):
            z=pm[a];total.extend(ofs+k for k in z);ofs+=len(z);cy.extend(cycles(z))
        pp.append(total);cys.append(tuple(sorted(cy)))
    reps={}
    for ts in product(*(g[1].keys() for g in gs)):
        hs=[]
        for inds in ix:
            x=np.array([[1]],np.int64)
            for t,a,(_,rt) in zip(ts,inds,gs):x=np.kron(x,rt[t][a])%p
            hs.append(x)
        reps[ts]=np.stack(hs)
    assert sum(h.shape[1]**2 for h in reps.values())==len(pp)
    perm=np.empty((512,len(pp)),np.int16);sg=np.empty_like(perm,np.int8)
    for g,z in enumerate(pp):
        inv=[z.index(i) for i in range(9)]
        for m in range(512):
            cols=[inv[i] for i in range(9) if m>>i&1]
            perm[m,g]=sum(1<<i for i in cols)
            sg[m,g]=(-1)**sum(u>v for j,u in enumerate(cols) for v in cols[j+1:])
    return reps,cys,perm,sg

@cache
def char(sh,cy):
    h=[1]+[0]*(max(sh)+len(sh)+1)
    for d in cy:
        for j in range(d,len(h)):h[j]+=h[j-d]
    for _ in range(4):h=[h[0]]+[h[i]-h[i-1] for i in range(1,len(h))]
    return int(fmpz_mat([[h[k] if (k:=sh[i]-i+j)>=0 else 0 for j in range(len(sh))] for i in range(len(sh))]).det())

def coordinates(groups,p,n,rng):
    t=[];w=[];R=[]
    for k,(g,c) in enumerate(zip(groups,(-1,3,-3,1))):
        start=len(t);t.extend([k]*g);w.extend([c*pow(g,-1,p)%p]*g)
        for j in range(g-1):
            a=[0]*9;a[start+j]=1;a[start+g-1]=-1;R.append(a)
    L=np.array([[1]*9,t],np.int64);B=np.asarray(R,np.int64)
    assert not np.any((L*np.array(w))@L.T%p) and not np.any((L*np.array(w))@B.T%p)
    assert nmod_mat(np.vstack([L,B]).tolist(),p).rank()==7
    flags=rng.integers(p,size=(n,5,5),dtype=np.int64)@B%p;T=np.zeros((512,n),np.int64)
    for i,j in combinations(range(9),2):T[(1<<i)|(1<<j)]=(t[j]-t[i])%p
    for h in range(1,6):
        for ix in combinations(range(9),h+2):
            m=sum(1<<i for i in ix)
            for j,k in enumerate(reversed(ix)):T[m]+=(-1)**j*(flags[:,h-1,k]*T[m^(1<<k)]%p)
            T[m]%=p
    for h in range(6):
        j=int(rng.integers(n));ix=tuple(sorted(map(int,rng.choice(9,h+2,False))))
        assert T[sum(1<<i for i in ix),j]==int(nmod_mat(np.vstack([L,flags[j,:h]])[:,ix].tolist(),p).det())
    return T

def test(sh,hs,p,seedoff,mix,extra,groups=(5,2,1,1)):
    st=perf_counter();reps,cy,pm,sign=atlas(groups,p);G=len(cy);dm=dimension(sh)
    chis=np.array([char(sh,c) for c in cy],np.int64);mult={}
    for t,x in reps.items():
        trace=x.trace(axis1=1,axis2=2)%p;trace=np.where(trace>p//2,trace-p,trace)
        amount=int(trace@chis);assert amount>=0 and amount%G==0;mult[t]=amount//G
    assert sum(m*reps[t].shape[1] for t,m in mult.items())==dm
    n=min(dm,max((m+reps[t].shape[1]-1)//reps[t].shape[1] for t,m in mult.items())+extra);nb=n+extra
    memory=G*(16*nb*n+2*512*n)
    if memory>410000000:raise MemoryError(('four-ray workspace',memory,dm))
    rng=np.random.default_rng(99171+dm+seedoff);rnd=Random(1469+dm+seedoff);T=coordinates(groups,p,n,rng)
    nonzero=np.any(T,axis=1)
    degrees=[2+sum(a>i for a in sh) for i in range(8)]
    proto=[z for h in hs if (z:=seed_table(degrees,h)) is not None]
    if not proto:return dict(dimension=dm,rank=0,reason='no compatible grade margins')
    # Enumerate a reproducible reservoir of actual raw states allowed by the
    # menu. Discard rows known to be identically zero at this packet fixture.
    reservoir=[];trials=0
    for trial in range(min(90000,max(2200,nb*mix*4))):
        if trial%1024==0:check_stop()
        z=draw(rnd.choice(proto),rnd);trials+=1
        if all(nonzero[m] for m in z):reservoir.append(z)
        if len(reservoir)>=max(350,nb*mix*2):break
    if not reservoir:return dict(dimension=dm,rank=0,reason='no applicable sampled rows',trials=trials)
    masks={m for z in reservoir for m in z}
    orbit={m:((T[pm[m]]*sign[m,:,None])%p).astype(np.uint16) for m in masks}
    Y=np.zeros((G,nb,n),np.int64)
    for j in range(nb):
        if j%4==0:check_stop()
        for z in rnd.choices(reservoir,k=mix):
            q=int(rng.integers(1,p))
            for m in z:q=q*orbit[m].astype(np.int64)%p
            Y[:,j]+=q
    Y%=p;del orbit
    A=Y.reshape(G,-1).astype(np.float64);del Y
    assert G*(p-1)**2<2**53;blocks={}
    for t,m in mult.items():
        if not m:continue
        check_stop();b=reps[t];f=b.shape[1];dual=b.transpose(1,2,0).reshape(f*f,G).astype(np.float64)
        tmat=np.rint(dual@A).astype(np.int64)%p
        mat=tmat.reshape(f,f,nb,n).transpose(2,0,3,1).reshape(nb*f,n*f)
        rank=int(nmod_mat(mat.tolist(),p).rank());assert rank<=m,(sh,t,m,rank)
        blocks[str(t)]=[f,m,rank]
    return dict(dimension=dm,rank=sum(f*r for f,m,r in blocks.values()),blocks=blocks,groups=groups,n=n,mix=mix,
                extra=extra,seed=seedoff,reservoir=len(reservoir),trials=trials,elapsed_s=perf_counter()-st)
