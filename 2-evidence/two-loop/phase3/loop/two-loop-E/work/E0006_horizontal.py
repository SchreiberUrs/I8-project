"""Spanning check for the barred degree of the marked local contact."""
from fractions import Fraction as F
from itertools import combinations
import json
import numpy as np
from E0006_b_audit import AX,SP,PAIRS,C,GG,blade,fixture,rvec
from E0006_marked import two,metric,trans

def kernel(data):
    a=[list(map(F,row)) for row in data]
    h=len(a);w=len(a[0]);piv=[];r=0
    for j in range(w):
        i=next((i for i in range(r,h) if a[i][j]),None)
        if i is None: continue
        a[i],a[r]=a[r],a[i]
        s=a[r][j];a[r]=[v/s for v in a[r]]
        for k in range(h):
            if k!=r and a[k][j]:
                c=a[k][j];a[k]=[x-c*y for x,y in zip(a[k],a[r])]
        piv.append(j);r+=1
        if r==h: break
    vs=[]
    for j in range(w):
        if j in piv: continue
        v=[F(0)]*w;v[j]=F(1)
        for i,p in enumerate(piv): v[p]=-a[i][j]
        vs.append(v)
    return r,np.asarray(vs,dtype=object)

def run():
    l,b,_,_=fixture()
    B=two(b,b);M=two(l,l)*metric;eta=(M*B).sum()
    rank,tan=kernel([b@C@g for g in GG])
    P=[two(b,r) for r in tan]
    pivot=next((i,j) for i,j in PAIRS if B[i,j])
    diff=[[(p[i,j]-p[pivot]*B[i,j]/B[pivot]) for p in P] for i,j in PAIRS]
    prank,ker=kernel(diff)
    vert=ker@tan
    assert (rank,prank,len(tan),len(vert))==(9,15,23,8)
    # Exact horizontal property of R1 and its exterior derivative R2.
    assert not trans(B,B).any()
    for v in vert:
        pv=two(b,v);tau=pv[pivot]/B[pivot]
        assert not (pv-tau*B).any() and (pv*M).sum()==tau*eta
    for p in P:
        assert not (trans(p,B)+trans(B,p)).any()
    # For T_raw, the two-form zeta(v,-) is proportional to sigma on the
    # entire tangent space. This directly prohibits two vertical legs in sT.
    sigma=b@C@tan.T
    pivot1=next(i for i,s in enumerate(sigma) if s)
    factors=[]
    for v in vert:
        assert b@C@v==0
        iv=v@C@tan.T
        q=iv[pivot1]/sigma[pivot1]
        assert not any(iv-q*sigma)
        factors.append(q)
    assert any(factors)
    return dict(pure_constraint_rank=rank,barred_tangent_dimension=len(tan),
        projective_plane_rank=prank,vertical_dimension=len(vert),
        differentiated_Plucker_identites=len(P),R2_vertical_horizontal_slots=len(vert)*len(P),
        vertical_Zeta_multipliers=[str(q) for q in factors],
        weight={"b":3,"R":2,"S3_or_S4":4},source_total=7*3+7*2+4,
        r_needed=7*3+7*2+4-18-2*2,dimension_of_horizontal_forms=15)

if __name__=='__main__':
    print(json.dumps(run(),indent=2))
