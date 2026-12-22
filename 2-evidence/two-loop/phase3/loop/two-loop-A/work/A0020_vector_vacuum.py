"""Four mixed graviton polarizations on a three-plane and their Clifford orbit.

Each flavour pair supplies an exterior symplectic two-form. Work in its
conserved number difference blocks, of sizes at most 6^4 for four pairs.
"""
from functools import lru_cache
from itertools import combinations,combinations_with_replacement,permutations,product
from math import comb,factorial,prod
from time import perf_counter
import json,sys
import physical_gravitino_cut
import numpy as np
from flint import nmod_mat,fmpz_mat
from A0013_angular_transfer import controls

def setup(L,p):
    kin=[[-L[0][2],-L[1][2],1,0],[-L[0][3],-L[1][3],0,1]]
    A=np.array(L+kin,dtype=np.int64)
    @lru_cache(None)
    def minor(rows,cols):
        if len(rows)!=len(cols):return 0
        if not rows:return 1
        return int(fmpz_mat(A[np.ix_(rows,cols)].tolist()).det())
    groups={}
    for d in range(-2,3):
        masks=[[i for i in range(4) if m>>i&1] for m in range(16)
               if (m&3).bit_count()-(m>>2).bit_count()==d]
        opposite=[[i for i in range(4) if m>>i&1] for m in range(16)
                  if (m&3).bit_count()-(m>>2).bit_count()==-d]
        H=np.zeros((16,len(masks),len(opposite)),dtype=np.int64)
        for sig in range(16):
            I=tuple(i for i in range(4) if sig>>i&1)
            for r,m in enumerate(masks):
                for c,k in enumerate(opposite):
                    da=[i for i in m if i<2];db=[i-2 for i in m if i>=2]
                    ra=[i+2 for i in k if i<2];rb=[i for i in k if i>=2]
                    H[sig,r,c]=(-1)**(len(I)*(len(I)-1)//2+len(ra)*len(db))*minor(tuple(da+ra),I)*minor(tuple(db+rb),I)
        groups[d]=H%p
    return groups

def coeff(degrees):
    # degrees_i counts occupied flavour pairs on leg i. A homogeneous pure
    # graviton in the mixed vector has degree 1, its dual has degree 3.
    T=np.zeros((16,)*4,dtype=np.int64)
    for deg in degrees:
        for pat in product(*[combinations(range(4),k) for k in deg]):
            sig=tuple(sum(1<<i for i,q in enumerate(pat) if f in q) for f in range(4))
            T[sig]+=1
    return T

def make(T,groups,k,p):
    # Transform each local pair index into a diagonal-relative matrix entry;
    # reduced small integer dot products are exact in binary64.
    H=T.copy()
    for i,v in enumerate(k):
        z=groups[v];out=np.tensordot(H.astype(np.float64),z.reshape(16,-1).astype(np.float64),axes=([0],[0]))
        H=out.astype(np.int64)%p
    dims=[groups[v].shape[1] for v in k]
    return H.reshape(sum(([m,m] for m in dims),[])).transpose(0,2,4,6,1,3,5,7).reshape(prod(dims),-1)

def main():
    controls();t=perf_counter();p=1009
    mode=sys.argv[1] if len(sys.argv)>1 else 'symmetric'
    degrees=[(1,1,3,3)] if mode=='ordered' else sorted(set(permutations((1,1,3,3))))
    T=coeff(degrees);L=[[1,0,2,3],[0,1,-1,4]];G=setup(L,p)
    ranks=[];defect=0
    keys=sorted(combinations_with_replacement(range(-2,3),4),key=lambda a:prod(G[d].shape[1] for d in a))
    for k in keys:
        controls();M=make(T,G,k,p);N=len(M);F=nmod_mat(M.tolist(),p);det=int(F.det());rank=N if det else F.rank()
        mult=factorial(4)//prod(factorial(k.count(v)) for v in set(k))
        defect+=(N-rank)*mult;ranks.append([list(k),N,rank,mult,det])
        if 'brief' in sys.argv and len(ranks)>=40:break
    print(json.dumps(dict(spinors=L,prime=p,mode=mode,flavour_occupation=degrees,
         blocks=ranks,rank_defect_on_tested_sectors=defect,seconds=perf_counter()-t),indent=2))
if __name__=='__main__':main()
