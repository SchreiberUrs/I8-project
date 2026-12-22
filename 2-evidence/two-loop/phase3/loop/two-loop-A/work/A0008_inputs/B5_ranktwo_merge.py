"""Pair-merge differential on the 41 longitudinal sections, in oriented determinant coordinates."""
from itertools import combinations
from pathlib import Path
import json,sys,random
import numpy as np
import B5_fourspan_sections as F
from geometric_trace_map import rr,det
P=1009
p2=list(combinations(range(7),2));p4=list(combinations(range(7),4));ij=list(combinations(range(8),2))
def frames(nlegs,nrows,count,seed):
    rng=np.random.default_rng(seed);r=rng.integers(0,P,(count,nrows,nlegs))
    r[:,:,-1]=-r[:,:,:-1].sum(axis=2)%P
    return r
def tabs(m):
    # Small fixed minors on conserved rows, with the same 7-label conventions for all inputs.
    x=np.array([[(r[0,i]*r[1,j]-r[0,j]*r[1,i])%P for i,j in p2] for r in m],dtype=np.int32)
    y=np.array([[det(r[:4,c],P) for c in p4] for r in m],dtype=np.int32)
    return x,y
def geom8(count,seed):
    data=frames(8,6,count,seed);rays=[];k=[]
    for r in data:
        for i,j in ij:
            ids=[a for a in range(8) if a!=i and a!=j]
            n=np.column_stack(((r[:,i]+r[:,j])%P,r[:,ids]))
            disc=det(n[:,:6],P);area=int((r[0,i]*r[1,j]-r[0,j]*r[1,i])%P)
            k.append((-1)**(i+j)*disc*area%P);rays.append(n)
    return (*tabs(rays),np.array(k,dtype=np.int64).reshape(count,28))
def pattern(rng):
    # Seven Pluecker brackets and one augmented four-minor span the given Schur module.
    e=[rng.randrange(21) for i in range(7)]
    if rng.random()<0.5:
        for j in range(rng.randrange(1,4)):e[-j-1]=e[j]
    return rng.randrange(35),sorted(e)
def word(a,c,x,y):
    s,i=F.orbit(p4[a]);phase=s.copy();fac=[]
    for j in c:
        t,k=F.orbit(p2[j]);phase*=t;fac.append(k)
    out=[]
    for ix in range(0,len(x),28):
        v=y[ix:ix+28,i]*phase
        for k in fac:v=v*x[ix:ix+28,k]%P
        out.extend(v.sum(axis=1)%P)
    return np.array(out,dtype=np.int64)
def run(lim=1600,only=0):
    x,y=tabs(frames(7,4,47,7542));piv={};rec=[];rng=random.Random(4250937)
    def add(v,p):
        for j,b in p.items():
            if v[j]:v=(v-int(v[j])*b)%P
        nz=np.flatnonzero(v)
        if len(nz):
            j=int(nz[0]);d=int(v[j]);p[j]=v*pow(d,-1,P)%P
            return j,d
    for n in range(lim):
        a,e=pattern(rng);v=word(a,e,x,y)
        if (pair:=add(v,piv)):rec.append((a,e,pair))
        if len(piv)==41:break
    print('source rank',len(piv),'attempts',n+1,flush=True)
    if only:return
    x,y,k=geom8(49,573881)
    print('target geometry ready',flush=True)
    cols=[];piv={}
    for n,(a,e,_) in enumerate(rec):
        v=(k*word(a,e,x,y).reshape(k.shape)).sum(axis=1)%P;cols.append(v)
        add(v,piv)
        if n%10==0:print('image',n+1,len(piv),flush=True)
    mat=np.array(cols,dtype=np.int64).T
    _,js,rs=rr(mat,P);value=int(det(mat[np.ix_(rs,js)],P))
    print('MERGE',len(rec),len(js),value,'rows',rs,'cols',js,flush=True)
    return rec,mat,rs,js,value
if __name__=='__main__':run(*map(int,sys.argv[1:]))
