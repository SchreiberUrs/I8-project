"""Direct tensor-product ranks for the symmetric normal-graviton state.

Uses elementary exterior projections onto the two diagonal and two relative
coordinates and direct Kronecker products. No Schur or symmetric powers.
"""
from itertools import combinations
from math import comb
from pathlib import Path
from time import perf_counter
import json
import physical_gravitino_cut
import numpy as np
from flint import nmod_mat
from A0013_angular_transfer import controls
ROOT=Path(__file__).resolve().parent

def direct(terms,p):
    blocks=[];n=0;total_det=1
    powers=[np.ones((6,1,1),dtype=np.int64)]
    one=np.array([t['one'] for t in terms],dtype=np.int64)%p
    for k in range(1,9):powers.append(np.stack([np.kron(a,b)%p for a,b in zip(powers[-1],one)]))
    for k in range(9):
        for a in range(9-k):
            b=8-k-a
            factors=np.array([pow(t['two'],a,p)*pow(t['zero'],b,p)%p for t in terms],dtype=np.int64)
            M=(factors[:,None,None]*powers[k]).sum(axis=0)%p
            v=int(nmod_mat(M.tolist(),p).det());assert v,(a,b,k)
            mult=comb(8,k)*comb(8-k,a);n+=mult*M.shape[0];total_det=total_det*pow(v,mult,p)%p
            blocks.append([a,b,k,M.shape[0],int(mult),v])
    assert n==65536
    return dict(prime=p,dimension=n,determinant_product=total_det,blocks=blocks)

def alternate():
    # Columns are the images of individual oscillators in a choice of four
    # independent covectors: two charges and two annihilators of their span.
    d=[[1,0,2,3],[0,1,-1,4]];r=[[-2,1,1,0],[-3,-4,0,1]]
    assert all(sum(x*y for x,y in zip(a,b))==0 for a in d for b in r)
    out=[]
    for i,j in combinations(range(4),2):
        det=lambda a,b:a[i]*b[j]-a[j]*b[i]
        out.append(dict(two=det(*d),zero=det(*r),one=[[det(a,b) for b in r] for a in d]))
    return d,out

def main():
    controls();t=perf_counter()
    rows=json.loads((ROOT/'A0019-symmetric-vacuum.json').read_bytes())['cases']
    known=[]
    for row in rows:
        z=direct(row['six_terms'],row['prime'])
        assert z['determinant_product']==row['block_determinant_product']
        known.append(z)
    d,terms=alternate();other=direct(terms,1000003)
    print(json.dumps(dict(known=known,independent_spinors=d,independent=other,seconds=perf_counter()-t),indent=2))
if __name__=='__main__':main()
