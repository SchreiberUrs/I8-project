"""Covariant D^11 F^9 family on the complete screened upper packet."""
from pathlib import Path
from time import perf_counter
import hashlib
import json
import sys
import physical_gravitino_cut
import numpy as np
from flint import nmod_mat
from A0019_metric_parent import PERMS
from A0019_nine_forms import pack_values,recipe
from A0013_angular_transfer import controls

ROOT=Path(__file__).resolve().parent
UV=(0,1,4,5,6)
JJ=(0,1,2,3,5,6)
AB=(0,1,2,3)

def span(z,p):
    e,d,K,L,weights,sw,tests=z
    out=np.zeros((len(sw),25,6,16),dtype=np.int64)
    active=0
    assert len(PERMS)*(p-1)**2 < 2**53
    for m in range(8):
        controls()
        I=np.array([i for i in range(8) if i!=m])[PERMS].T
        for f in range(len(sw)):
            live=np.flatnonzero(d[f,I[0],I[1]])
            if not len(live):continue
            H=I[:,live]
            k=K[:,f,m][:,H[0],H[1]]*weights[:,None]%p
            l=L[:,f,m][:,H[4],H[np.array(JJ)]] # 8 orientations x 6 x permutations
            q=(k[:,None,:]*l).sum(axis=0)%p
            q=q*d[f,H[0],H[1]][None,:]%p
            good=np.flatnonzero(np.any(q!=0,axis=0))
            if not len(good):continue
            active+=len(good)
            D=H[:,good];q=q[:,good].T
            x=e[f,D[2],D[np.array(UV)],D[3]]
            y=e[f,D[3],D[np.array(UV)],D[2]]
            left=(x[:,None,:]*y[None,:,:]%p).reshape(25,-1).astype(np.float64)
            a=e[f,D[5],D[np.array(AB)],D[6]]
            b=e[f,D[6],D[np.array(AB)],D[5]]
            ab=(a[:,None,:]*b[None,:,:]%p).reshape(16,-1).T
            right=(q[:,:,None]*ab[:,None,:]%p).reshape(-1,96).astype(np.float64)
            out[f]+=(left@right).astype(np.int64).reshape(25,6,16)%p
    return out.reshape(len(sw),-1)%p,active

def main():
    p=int(sys.argv[1]) if len(sys.argv)>1 else 1009
    t=perf_counter();z=pack_values(p);s=perf_counter()
    A,active=span(z,p);u=perf_counter()
    x=recipe(0);named=np.ravel_multi_index((UV.index(x[0]),UV.index(x[1]),JJ.index(x[2]),AB.index(x[3]),AB.index(x[4])),(5,5,6,4,4))
    target=sum(int(v)*int(q) for v,q in zip(z[-2],A[:,named]))%p
    assert target=={1009:218,65537:65073}[p]
    mat=nmod_mat(A.tolist(),p)
    R,rank=mat.rref()
    cols=[next(j for j in range(R.ncols()) if R[i,j]) for i in range(rank)]
    T,rt=nmod_mat(A[:,cols].T.tolist(),p).rref()
    rows=[next(j for j in range(T.ncols()) if T[i,j]) for i in range(rt)]
    assert rt==rank
    det=int(nmod_mat(A[np.ix_(rows,cols)].tolist(),p).det());assert det
    path=ROOT/f'A0019-forms-span-{p}.npz'
    np.savez_compressed(path,matrix=A.astype(np.uint32),pivot_columns=cols,pivot_rows=rows)
    print(json.dumps(dict(prime=p,shape=list(A.shape),rank=rank,minor=det,named_column=int(named),original_row_on_named=target,
       active=active,matrix_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),pivot_columns=cols,pivot_rows=rows,
       current_checks=z[-1],prepare_seconds=s-t,evaluate_seconds=u-s,seconds=perf_counter()-t),indent=2))
if __name__=='__main__':main()
