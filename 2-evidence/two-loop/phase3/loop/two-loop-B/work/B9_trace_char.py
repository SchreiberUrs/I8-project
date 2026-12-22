"""Schur multiplicities for a one-transverse-column alternating-volume trace."""
import os
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[key]='1'
from B8_nine_plane_d9 import W,Q,fmpz_mat,sha256,json
from collections import Counter
from itertools import permutations,combinations,product
from functools import cache
from pathlib import Path
from math import prod,factorial
import numpy as np

def parts(n,k=1):
    if not n:yield ()
    for j in range(k,n+1):
        for v in parts(n-j,j):yield (j,)+v
def sym(lam,n):
    k=len(lam);N=max(lam)+k
    res=Q()
    for cy in parts(n):
        h=[1]+[0]*N
        for d in cy:
            for j in range(d,N+1):h[j]+=h[j-d]
        h=[1]+[a-b for a,b in zip(h[1:],h)]
        mat=[[h[d] if d>=0 else 0 for j in range(k) for d in [lam[i]-i+j]] for i in range(k)]
        res+=Q(int(fmpz_mat(mat).det()),prod(i**v*factorial(v) for i,v in Counter(cy).items()))
    assert res.denominator==1
    return int(res)
def sign(r):return (-1)**sum(a>b for a,b in combinations(r,2))
def positive(lam,n,minimum):
    k=len(lam);rho=list(range(k-1,-1,-1))
    maxima=tuple(a+b for a,b in zip(lam,rho));shape=tuple(x+1 for x in maxima)
    degrees=sum(lam)-minimum*(n-1)
    A=np.zeros((n+1,)+shape,dtype=np.int64)
    A[(0,)+(0,)*k]=1
    for wt in product(*map(range,shape)):
        if not minimum<=sum(wt)<=degrees:continue
        src=tuple(slice(0,l-v) for v,l in zip(wt,shape))
        dst=tuple(slice(v,l) for v,l in zip(wt,shape))
        for i in range(1,n+1):A[(i,)+dst]+=A[(i-1,)+src]
    table=[]
    for j in range(k+1):
        v=0
        for p in permutations(range(k)):
            z=tuple(lam[i]+p[i]-i for i in range(k))
            for e in combinations(range(k),j):
                ix=tuple(a-(i in e) for i,a in enumerate(z))
                if min(ix)>=0:v+=sign(p)*int(A[(n,)+ix])
        table.append(v)
    return table,sum((-1)**i*t for i,t in enumerate(table))
def main():
    for n,l in [(5,(2,2,2,2)),(7,(4,4,4,4)),(9,(6,6,6,6)),(10,(6,6,6,6,1))]:
        print(n,l,sym(l,n),positive(l,n,2),flush=True)
if __name__=='__main__':main()
