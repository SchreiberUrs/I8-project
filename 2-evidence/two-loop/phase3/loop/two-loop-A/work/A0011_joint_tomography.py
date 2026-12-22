"""Rank of one-normal angular tomography with a transverse spectator velocity.
This tests the actual five-plane spin-3/2 projector on the full tensor product,
before imposing any particular physical source tester or other Ward relations."""
from A0010_fiveplane import basis,matrices
from A0010_verify_matrix import W,controls
from replay_A0010 import digest
from flint import fmpz_mat
from itertools import combinations_with_replacement
from pathlib import Path
import numpy as np,json
def main():
    controls();m,B=basis();om=matrices()[-1]
    assert np.array_equal(om,sum(b@b.T for b in B))
    cols=7*56;rows=[]
    for i,j in combinations_with_replacement(range(7),2):
        T=np.zeros((8,cols),dtype=np.int64)
        T[:,56*i:56*(i+1)]+=B[j].T
        if j!=i:T[:,56*j:56*(j+1)]+=B[i].T
        rows.extend(T.tolist())
    A=fmpz_mat(rows);rank=A.rank()
    K,n=A.nullspace();assert n==cols-rank
    w=min(([int(K[i,k]) for i in range(cols)] for k in range(n)),key=lambda v:sum(bool(z) for z in v))
    from math import gcd
    d=gcd(*w);w=[z//d for z in w];assert not any(A*fmpz_mat([[v] for v in w]))
    block=np.array(w,dtype=int).reshape(7,56)
    sep=[(i,j,k,int(v)) for i in range(7) for j in range(7) for k,v in enumerate(B[j].T@block[i]) if v]
    assert sep and all(i!=j for i,j,k,v in sep)
    assert fmpz_mat(om.tolist()).rank()==56
    return dict(ordinary_spin_space=56,velocity_dimension=7,same_normal_coefficients=len(rows),
        same_normal_rank=rank,same_normal_kernel=n,separate_normals_rank=cols,
        kernel_witness=[(i,m[k],int(z)) for i,row in enumerate(block) for k,z in enumerate(row) if z],
        separate_normal_nonzero=sep,sha256={p.name:digest(p) for p in (Path(__file__),W/'A0010_fiveplane.py')})
if __name__=='__main__':print(json.dumps(main(),indent=1))

