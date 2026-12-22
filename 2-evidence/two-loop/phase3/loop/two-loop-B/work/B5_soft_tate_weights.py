"""Highest-weight coordinates for the three-hard/four-soft Tate test."""
import sys
from pathlib import Path
from functools import cache
from itertools import product, permutations
from collections import Counter
import numpy as np
from B5_soft_clifford_modules import mod, diff, P, W, B, sops
libs=Path(__file__).resolve().parents[3]/'work'/'two-loop'/'chi9-seven'/'work'/'libs'
sys.path.insert(0,str(libs))
from flint import nmod_mat
import os
K=tuple(os.environ.get('I8_TATE_LEGS','extra,mid,small,small').split(','))
roots=((2,-2,0),(0,2,-2),(0,0,2),(-2,2,0),(0,-2,2),(0,0,-2))
def add(a,b):return tuple(map(sum,zip(a,b)))
def configs(n):return [d for d in product(range(n+1),repeat=4) if sum(d)==n and all(v<={'zero':0,'small':2}.get(k,n) for k,v in zip(K,d))]
@cache
def spaces(d):return tuple(mod(k,e) for k,e in zip(K,d))
@cache
def groups(k,d):
    ws=mod(k,d).weights
    return {a:np.flatnonzero(np.all(ws==a,axis=1)) for a in set(map(tuple,ws))}
@cache
def count(d):
    c=Counter({(0,0,0):1})
    for k,e in zip(K,d):
        z=Counter()
        for b,g in groups(k,e).items():
            for a,h in c.items():z[add(a,b)]+=h*len(g)
        c=z
    return c
@cache
def basis(d,a):
    gs=[groups(k,e) for k,e in zip(K,d)];ids=[]
    for w0,w1,w2 in product(*gs[:3]):
        last=tuple(x-u-v-y for x,u,v,y in zip(a,w0,w1,w2))
        if last in gs[3]:ids.extend(product(gs[0][w0],gs[1][w1],gs[2][w2],gs[3][last]))
    arr=np.array(ids,dtype=np.int32).reshape(-1,4)
    return arr,{tuple(v):j for j,v in enumerate(arr)}
def multiplicity(d,a):
    rho=(5,3,1);c=count(d);total=0
    for perm in permutations(range(3)):
        parity=(-1)**sum(i>j for h,i in enumerate(perm) for j in perm[h+1:])
        for signs in product((-1,1),repeat=3):
            delta=tuple(x+r-s*rho[p] for x,r,s,p in zip(a,rho,signs,perm))
            total+=parity*int(np.prod(signs))*c[delta]
    return total
def dest(d,i):
    e=list(d);e[i]+=1
    return tuple(e)
@cache
def links(d,a,op,slot=-1):
    src,_=basis(d,a)
    if slot<0:
        b=add(a,roots[op]);e=d;pieces=[(i,m.A[op]) for i,m in enumerate(spaces(d))]
    else:
        b=add(a,tuple(W[op]));e=dest(d,slot)
        pieces=[(slot,((-1)**sum(d[:slot]))*diff(K[slot],d[slot])[op])]
    _,ix=basis(e,b);rows=[];cols=[];vals=[]
    for i,A in pieces:
        for h,j in zip(*np.nonzero(A)):
            use=np.flatnonzero(src[:,i]==j)
            u=src[use].copy();u[:,i]=h
            rows.extend(ix[tuple(z)] for z in u);cols.extend(use);vals.extend([int(A[h,j])]*len(use))
    return tuple(np.asarray(v,np.int32) for v in (rows,cols,vals))
def operator(d,a,op):
    out=np.zeros((len(basis(d,add(a,roots[op]))[0]),len(basis(d,a)[0])),np.int64)
    r,c,v=links(d,a,op);np.add.at(out,(r,c),v)
    return out%P
def act(d,a,op,x,slot=-1):
    b=add(a,roots[op] if slot<0 else W[op]);e=d if slot<0 else dest(d,slot)
    out=np.zeros((len(basis(e,b)[0]),x.shape[1]),np.int64)
    r,c,v=links(d,a,op,slot)
    if len(r):np.add.at(out,r,v[:,None]*x[c])
    return out%P
@cache
def highest(d,a):
    n=multiplicity(d,a);l=len(basis(d,a)[0])
    if n==0:return np.zeros((l,0),np.int64)
    A=np.vstack([operator(d,a,k) for k in range(3)])
    M=nmod_mat(A.tolist(),P);N,nn=M.nullspace()
    assert nn==n,(d,a,n,nn)
    return np.array([[int(N[i,j]) for j in range(n)] for i in range(l)],np.int64)
def main():
    for g,weights in enumerate(([(1,1,1)],[(0,0,0),(2,2,2)],[(1,1,1),(3,3,3)]),1):
        dims=[sum(multiplicity(d,a) for d in configs(g)) for a in weights]
        print(g,dims,max(len(basis(d,a)[0]) for d in configs(g) for a in weights),flush=True)
if __name__=='__main__':main()


