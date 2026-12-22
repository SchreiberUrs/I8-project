"""Check the fixed spacetime Cartan-pure slice with the actual split CJS gamma
matrices, as polynomial bilinear restrictions on the whole common eight-space.
"""
from itertools import combinations
from functools import reduce
from pathlib import Path
import json
from A0006_seven_markings import G,SIG,sl,nullbasis,EYE,np
from physical_gravitino_cut import fmpz_mat
from A0006_benchmark import controls
def rk(M):return fmpz_mat(M.tolist()).rank()
def main():
    controls();p,q=[sl(nullbasis(i)) for i in range(2)]
    L=np.vstack((p,q));ker,n=fmpz_mat(L.tolist()).nullspace()
    R=np.array([[int(ker[i,j]) for j in range(n)] for i in range(32)],dtype=np.int64)
    assert n==8 and not (L@R).any()
    B=reduce(np.matmul,G[5:10],EYE)
    def form(g):
        F=R.T@B@g@R;return F+F.T
    assert not any(form(g).any() for g in G)
    DD={(i,j):form(G[i]@G[j]) for i,j in combinations(range(11),2)}
    quadr=next(v for v in DD.values() if v.any())
    assert rk(quadr)==8
    index=np.argwhere(quadr!=0)[0];r,s=map(int,index)
    scale=int(quadr[r,s]);nonzero={}
    for (i,j),v in DD.items():
        if v.any():
            assert np.array_equal(v*scale,int(v[r,s])*quadr);nonzero[f'{i},{j}']=int(v[r,s])
    # On our real split exterior frame choose an actual rational null spinor.
    u=next(R[:,i] for i in range(8) if not quadr[i,i]);assert np.any(u)
    rows=np.array([g@u for g in G]).T
    assert rk(rows)==6 # a maximal isotropic annihilator in eleven dimensions
    # Evaluate geometrically independent normal symbols at this point of the quadric.
    s=fmpz_mat([[int(k) for k in row] for row in np.array([G[i]@u for i in (2,3,4,7,8,9,10)]).T])
    assert s.rank()==4
    # Transverse Clifford coefficient heads are orthogonal to the creator,
    # and their image has a 3-dimensional null annihilator in the 7-vector.
    print(json.dumps(dict(common_spinor_dimension=n,vector_quadratics_zero=11,
        twoform_components_tested=len(DD),plane_area_coefficients=nonzero,
        common_quadratic=quadr.tolist(),quadratic_rank=8,cartan_annihilator_dimension=11-rk(rows),
        transverse_Clifford_rank=s.rank(),transverse_annihilator_dimension=7-s.rank()),indent=2))
if __name__=='__main__':main()
