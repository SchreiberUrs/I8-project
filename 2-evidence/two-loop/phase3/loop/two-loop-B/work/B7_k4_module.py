"""First-order k=4 opposite-ray slice; exact integral projected screen generators."""
from B5_soft_clifford_modules import extops,O,eye,masks,Vwt,W,packed,vops,P,mod,diff,rr,sg
from B5_soft_tate_weights import nmod_mat
from functools import cache
from itertools import combinations_with_replacement,product
from collections import Counter
import numpy as np
from flint import fmpz_mat,fmpq_mat
from pathlib import Path
from hashlib import sha256
import json
R=Path(__file__).resolve().parent
@cache
def omprod(seq,seed,l):
    if not seq:
        return eye(len(masks(8,l)))[seed]
    A=omprod(seq[1:],seed,l); deg=2*(len(seq)-1)+l
    x=np.zeros(len(masks(8,deg+2)),np.int64); ix={w:i for i,w in enumerate(masks(8,deg+2))}
    for i in np.flatnonzero(O[seq[0]]):
        a=masks(8,2)[i]
        for j in np.flatnonzero(A):
            b=masks(8,deg)[j]
            if not a&b:x[ix[a|b]]+=O[seq[0],i]*A[j]*sg(a,b)
    return x
def candidates(d):
    n=4-d;l=d
    for seq in combinations_with_replacement(range(7),n):
        for seed in range(len(masks(8,l))):
            z=np.zeros((7,len(masks(8,6-d))),np.int64)
            for i,m in Counter(seq).items():
                s=list(seq);s.remove(i);z[i]=m*omprod(tuple(s),seed,l)
            yield np.r_[z.ravel(),omprod(seq,seed,l)]
@cache
def raw(d):
    A,D,T=extops(6-d); H,U,G=extops(8-d)
    V=np.array([np.kron(v,eye(len(T)))+np.kron(eye(7),a) for v,a in zip(vops,A)])
    return packed([V,H]),packed([np.array([np.kron(eye(7),u) for u in D]),U]),np.vstack(((Vwt[:,None]+T[None,:]).reshape(-1,3),G))
def select(M,wt):
    cols=[]; groups={}
    for j,v in enumerate(M.T):
        use=np.flatnonzero(v)
        if len(use):
            w=tuple(wt[use[0]]);assert np.all(wt[use]==w)
            groups.setdefault(w,[]).append(j)
    for w,js in sorted(groups.items()):
        rs=np.flatnonzero(np.all(wt==w,axis=1));A=M[np.ix_(rs,js)]
        _,cs,_=rr(A,P);V=fmpz_mat(A.tolist())
        assert V.rank()==len(cs)
        cols.extend(js[j] for j in cs)
    return M[:,cols]
@cache
def basis(d):
    A,D,wt=raw(d)
    if d in (0,1):return select(np.column_stack(list(candidates(d))),wt)
    if d==2:
        grav=np.vstack((np.zeros((7*70,7),np.int64),mod('large',0).C))
        return select(np.column_stack([*(f@basis(1) for f in raw(1)[1]),grav]),wt)
    return eye(len(wt))
def run():
    dims=[]
    for d in (0,1,2,3):
        C=basis(d);dims.append(C.shape);print(d,C.shape,flush=True)
    if dims[2][1]==dims[2][0]-57:print('lower charge closure exhausts the four-form complement',flush=True)
if __name__=='__main__':run()

