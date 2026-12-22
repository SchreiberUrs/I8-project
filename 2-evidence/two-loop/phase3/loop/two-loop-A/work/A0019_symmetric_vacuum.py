"""The S4-symmetric zero-charge normal-graviton tester is cyclic on four particles.

In a tangent three-plane the four null spinors have a common eight-dimensional
multiplicity. The diagonal Clifford algebra acts only in two spinor directions
per multiplicity. A 2 by 2 Schur-Weyl reduction tests all Schmidt blocks
using matrices of size at most nine. One nonzero prime suffices for cyclicity.
"""
from itertools import combinations
from math import comb,lcm,prod
from time import perf_counter
import json
import physical_gravitino_cut
from flint import fmpq_mat,nmod_mat
from A0013_angular_transfer import controls

def sympow(B,d,p):
    # Column t is the transform of x^(d-t)y^t.
    return [[sum(comb(d-t,a)*comb(t,r-a)*B[0][0]**(d-t-a)*B[1][0]**a*
                 B[0][1]**(t-r+a)*B[1][1]**(r-a)
                 for a in range(max(0,r-t),min(d-t,r)+1))%p
             for t in range(d+1)] for r in range(d+1)]

def wedge2(u,v,i,j):
    return u[i]*v[j]-u[j]*v[i]

def setup(L):
    # These two kernel vectors use the identity first two columns of L.
    w=[[-L[0][2],-L[1][2],1,0],[-L[0][3],-L[1][3],0,1]]
    t=fmpq_mat(L+w).transpose()
    coords=t.inv()
    den=lcm(*(int(v.q) for row in coords.tolist() for v in row))
    u,v,x,y=[[int(den*z) for z in row] for row in coords.tolist()]
    return [dict(pair=(i,j),two=wedge2(u,v,i,j),zero=wedge2(x,y,i,j),
                 one=[[wedge2(a,b,i,j) for b in (x,y)] for a in (u,v)])
            for i,j in combinations(range(4),2)],den

def analyse(L,p):
    terms,scale=setup(L);res=[];overall=1;dimension=0
    for k in range(9):
        for a in range(9-k):
            b=8-k-a
            for j in range(k//2+1):
                d=k-2*j
                M=[[0]*(d+1) for _ in range(d+1)]
                for t in terms:
                    h=t['one'];det=h[0][0]*h[1][1]-h[0][1]*h[1][0]
                    coef=t['two']**a*t['zero']**b*det**j%p
                    A=sympow(h,d,p)
                    for r in range(d+1):
                        for c in range(d+1):M[r][c]=(M[r][c]+coef*A[r][c])%p
                v=int(nmod_mat(M,p).det());assert v,(L,p,k,a,j,M)
                multiplicity=comb(8,k)*comb(8-k,a)*(comb(k,j)-(comb(k,j-1) if j else 0))
                dimension+=(d+1)*multiplicity;overall=overall*pow(v,multiplicity,p)%p
                res.append([a,b,k,j,d+1,multiplicity,v])
    assert dimension==2**16 and overall
    return dict(spinors=L,single_copy_coordinate_scale=scale,six_terms=terms,prime=p,
                schur_blocks=res,Schmidt_dimension=dimension,block_determinant_product=overall,
                cyclic_Clifford_orbit=dimension**2)

def main():
    controls();st=perf_counter()
    L=[[1,0,1,1],[0,1,1,3]]
    cases=[analyse(L,p) for p in (1009,65537)]
    print(json.dumps(dict(symmetric_terms=6,rational_single_particle_flavours=8,
                          cases=cases,seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()
