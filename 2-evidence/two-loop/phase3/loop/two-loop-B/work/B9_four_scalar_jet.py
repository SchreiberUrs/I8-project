"""Value and directional gradient of the published matched scalar on all four-plane balanced daughters."""
import os
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[key]='1'
from B9_upper_firstjet import W,F,mat,piv,vol,U,fmpq,sha256,json
from B8_nine_plane_d9 import fmpz_mat
from pathlib import Path
from itertools import combinations
from functools import cache
import sys
S=W.parents[2]/'work/two-loop-strategy'
sys.path.insert(0,str(S))
from rank_four_basis import FROZEN,moved_edge
from rank_four_symbols import orbit_groups,np
from verify_rank_four_identity import LAMBDA
@cache
def terms(n):
    if n==5:return [(1,np.array([[0,0]],dtype=np.int16),np.array([1],dtype=np.int64))]
    if n==7:return [(1,c.T.repeat(2,axis=1),np.ones(c.shape[1],dtype=np.int64)) for key,c in orbit_groups(7,True)]
    assert n==9
    result=[(coef,c.T.repeat(2,axis=1),np.ones(c.shape[1],dtype=np.int64)) for coef,(key,c) in zip(LAMBDA,orbit_groups(9,True))]
    assert len(result)==4
    for scale,graph in zip(LAMBDA[4:],FROZEN):
        a=np.stack([moved_edge(e) for e in graph],axis=1)
        # The row sign is independent of the order of the six determinant factors.
        ix,rt=np.unique(np.sort(abs(a)-1,axis=1),axis=0,return_inverse=True)
        freq=np.zeros(len(ix),np.int64)
        np.add.at(freq,rt,np.prod(np.sign(a).astype(np.int64),axis=1))
        take=freq!=0
        result.append((scale,ix[take],freq[take]))
    return result
def safe_sum(v,bound):
    size=max(1,min(len(v),(2**61)//max(1,bound)))
    return sum(int(v[i:i+size].sum()) for i in range(0,len(v),size))
@cache
def integer_scalar(h):
    n=len(h);ids=list(combinations(range(n),4))
    ds=np.array([int(fmpz_mat([h[k] for k in iy]).det()) for iy in ids],dtype=np.int64)
    peak=max(1,int(abs(ds).max()))
    total=0;grad_d=[0]*len(ids)
    for factor,ix,counts in terms(n):
        deg=ix.shape[1];countmax=max(1,int(abs(counts).max()))
        assert peak**deg*countmax<2**61
        val=ds[ix];terms0=np.prod(val,axis=1)*counts
        total+=factor*safe_sum(terms0,peak**deg*countmax)
        # Accumulate each bounded block as int64. The exact accumulated answer is a Python integer.
        bound=countmax*peak**(deg-1)
        steps=max(1,min(len(ix),(2**61)//(bound*deg)))
        for start in range(0,len(ix),steps):
            here=val[start:start+steps];sel=ix[start:start+steps]
            rr=np.zeros(len(ids),dtype=np.int64)
            for j in range(deg):
                prod=np.prod(here[:,:j],axis=1)*np.prod(here[:,j+1:],axis=1)*counts[start:start+steps]
                np.add.at(rr,sel[:,j],prod)
            for j,x in enumerate(rr):grad_d[j]+=factor*int(x)
    den=252 if n==9 else 1
    grad=[[0 for a in range(4)] for i in range(n)]
    for k,idx in enumerate(ids):
        if not grad_d[k]:continue
        vals=[h[i] for i in idx]
        for j,i in enumerate(idx):
            for a in range(4):
                det=int(fmpz_mat(vals[:j]+[U[a]]+vals[j+1:]).det())
                grad[i][a]+=grad_d[k]*det
    assert sum(h[i][a]*grad[i][a] for i in range(n) for a in range(4))==4*(n-3)*total
    return fmpq(total,den),tuple(tuple(fmpq(v,den) for v in row) for row in grad)
def scalar(h,c):
    h=tuple(tuple(map(int,z)) for z in h)
    t,g=integer_scalar(h);an=piv(mat(h).transpose())
    l=mat([h[i] for i in an]).solve(mat([[c[i]] for i in an])).entries()
    cr=[F(a)-sum(b*x for b,x in zip(v,l)) for a,v in zip(c,h)]
    return t,[sum(v*gg[a] for v,gg in zip(cr,g)) for a in range(4)]
