"""Project the deficient four-dimensional spin-half slot to true five-
dimensional spin 3/2 along one of seven transverse normal directions.
The sum of these projections is invertible on the full 56. The trace-free
normal-pair tensor is the only possible discrepancy for an invariant source.
"""
from itertools import combinations
import numpy as np,json
from A0010_trace import side
from physical_gravitino_cut import fmpz_mat
def basis():
    triples=((1,2,3),(1,4,5),(1,7,6),(2,4,6),(2,5,7),(3,4,7),(3,6,5))
    mul={}
    for i,j,k in triples:
        for x,y,z in ((i,j,k),(j,k,i),(k,i,j)):mul[x,y]=(1,z);mul[y,x]=(-1,z)
    M=sorted(sum(1<<j for j in col) for col in combinations(range(8),3))
    ds=[]
    for i in range(1,8):
        om=[]
        for j in range(8):
            s,k=(1,i) if j==0 else (-1,0) if i==j else mul[i,j]
            if k<j:om.append(((1<<k)|(1<<j),s))
        B=np.zeros((56,8),int)
        for j in range(8):
            for m,v in om:
                if not m>>j&1:B[M.index(m|(1<<j)),j]+=v*side(m,1<<j)
        assert np.array_equal(B.T@B,3*np.eye(8,dtype=int))
        ds.append(B)
    return M,ds
def matrices():
    masks,B=basis();A=[b@b.T for b in B];K=sum(A)
    assert np.array_equal(K@K,11*K-18*np.eye(56,dtype=int))
    # Eigenvalues of the orbit sum on the 8 and 48 are found, not assumed.
    return masks,A,K
def main():
    masks,A,K=matrices();I=np.eye(56,dtype=int)
    ki=11*I-K;assert np.array_equal(K@ki,18*I)
    proj=[7*a@ki for a in A]
    assert np.array_equal(sum(proj),7*18*I)
    counts={str(z):int(list(np.diag(proj[0])).count(z)) for z in sorted(set(np.diag(proj[0])))}
    return dict(singular_multiplicities={str(i):56-fmpz_mat((K-i*I).tolist()).rank() for i in (2,9)},
                diagonal_numerator_counts=counts,denominator=18,rank_each=[fmpz_mat(a.tolist()).rank() for a in A])
if __name__=='__main__':print(json.dumps(main(),indent=2))
