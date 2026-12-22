"""Direct Schmidt blocks for four identical purely tangent metric testers.

Each leg has six double-pair terms of coefficient 4 and its two volume
terms of coefficient 6 as derived from the CJS free supersymmetry matrices.
"""
from functools import lru_cache
from itertools import combinations,combinations_with_replacement,permutations,product
from math import factorial,prod
from pathlib import Path
from time import perf_counter
import json,sys
import physical_gravitino_cut
import numpy as np
from flint import fmpz_mat,nmod_mat
from A0013_angular_transfer import controls
ROOT=Path(__file__).resolve().parent
def bits(mask):return tuple(i for i in range(4) if mask>>i&1)
def charge(mask):return (mask&3).bit_count()-(mask>>2).bit_count()

def calc(L,p,pair_weights,volumes,brief=False):
    tang=(L+[[-L[0][2],-L[1][2],1,0],[-L[0][3],-L[1][3],0,1]])
    A=np.array(tang,dtype=np.int64)
    masks={d:[m for m in range(16) if charge(m)==d] for d in range(-2,3)}
    @lru_cache(None)
    def minor(rows,mask):
        c=bits(mask)
        if len(rows)!=len(c):return 0
        return int(fmpz_mat(A[np.ix_(rows,c)].tolist()).det()) if c else 1
    @lru_cache(None)
    def local(x,y,d):
        R=15^(x|y);allowed=[m for m in range(16) if m&R==m]
        t=x.bit_count()-y.bit_count();rr=masks[t-d]
        H=np.zeros((len(allowed),len(masks[d]),len(rr)),dtype=np.int64)
        for z,b in enumerate(allowed):
            X=x|b;Y=y|b
            sgn=sum(i<j for i in bits(Y) for j in bits(X))
            for i,dm in enumerate(masks[d]):
                da=bits(dm&3);db=bits(dm>>2)
                for j,rm in enumerate(rr):
                    ra=tuple(v+2 for v in bits(rm&3));rb=tuple(v+2 for v in bits(rm>>2))
                    H[z,i,j]=(-1)**(sgn+len(ra)*len(db))*minor(da+ra,X)*minor(db+rb,Y)
        return H.reshape(len(allowed),-1)%p
    @lru_cache(None)
    def coef(R):
        legs=bits(R);ok=[m for m in range(16) if m&R==m];idx={m:i for i,m in enumerate(ok)}
        T=np.zeros((len(ok),)*4,dtype=np.int64)
        for pairings in product(list(combinations(range(4),2)),repeat=len(legs)):
            m=tuple(idx[sum(1<<a for a,h in zip(legs,pairings) if i in h)] for i in range(4))
            T[m]=prod(pair_weights[tuple(q)] for q in pairings)%p
        return T
    def subblock(D,T):
        E=tuple(T-d for d in D);m=[len(masks[d]) for d in D];n=[len(masks[e]) for e in E]
        total=np.zeros((prod(m),prod(n)),dtype=np.int64)
        for x in range(16):
            for y in range(16):
                if x&y or x.bit_count()-y.bit_count()!=T:continue
                R=15^(x|y);Z=coef(R)
                for d in D:
                    G=local(x,y,d)
                    Z=np.tensordot(Z.astype(np.float64),G.astype(np.float64),axes=([0],[0])).astype(np.int64)%p
                B=Z.reshape(sum(([a,b] for a,b in zip(m,n)),[])).transpose(0,2,4,6,1,3,5,7).reshape(prod(m),prod(n))
                total+=volumes[0]**x.bit_count()*volumes[1]**y.bit_count()*B
        # Move each relative block past succeeding diagonal blocks.
        sg=sum(E[i]*D[j] for i in range(4) for j in range(i+1,4))
        return total*((-1)**(sg%2))%p
    group=[g for g in permutations(range(4)) if all(pair_weights[i,j]==pair_weights[tuple(sorted((g[i],g[j])))] for i,j in combinations(range(4),2))]
    def orbit(w):return {tuple(w[i] for i in g) for g in group}
    reps=sorted({min(orbit(tuple(v-min(D) for v in D))) for D in product(range(-2,3),repeat=4)})
    cases=[]
    for w in reps:
        ds=[tuple(z+k for z in w) for k in range(-2,3-max(w))]
        # Column weights are opposites up to a common shift. Order using -D.
        size=sum(prod(len(masks[v]) for v in d) for d in ds)
        cases.append((size,w,ds))
    res=[];defect=dimension=0
    for size,w,ds in sorted(cases):
        controls()
        M=np.block([[subblock(D,D[0]-F[0]) for F in ds] for D in ds])
        assert M.shape==(size,size)
        mat=nmod_mat(M.tolist(),p);det=int(mat.det());rank=size if det else mat.rank()
        mult=len(orbit(w));dimension+=size*mult
        defect+=mult*(size-rank);res.append([list(w),size,rank,mult,det])
        if brief and len(res)>=10:break
    if not brief:assert dimension==65536
    return dict(spinors=L,prime=p,dimension=dimension,modular_rank_defect=defect,blocks=res)
def main():
    st=perf_counter();p=int(sys.argv[1]) if len(sys.argv)>1 else 1009
    m=int(sys.argv[2]) if len(sys.argv)>2 and sys.argv[2].isdigit() else 8
    f=json.loads((ROOT/('A0020-tangent-fock'+('' if m==8 else '-'+str(m))+'.json')).read_bytes())
    h=f['pure_tangent_traceless'];assert len(h)==8 and h['105']==h['150']
    pairs={(i,j):int(h[str((3<<(2*i))|(3<<(2*j)))]) for i,j in combinations(range(4),2)}
    z=calc([[1,0,2,3],[0,1,-1,4]],p,pairs,(int(h['105']),int(h['150'])),'brief' in sys.argv)
    print(json.dumps(dict(**z,seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()
