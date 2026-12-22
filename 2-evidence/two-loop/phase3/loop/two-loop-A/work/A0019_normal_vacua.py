"""Exact four-normal-graviton creation test, and centered Gram incidence geometry."""
from fractions import Fraction as Q
from itertools import combinations_with_replacement
from pathlib import Path
from random import Random
from time import perf_counter
import json
import physical_gravitino_cut
from flint import fmpq_mat,nmod_mat
from A0012_onepoint_upper import chart
from A0012_top_waves import G
from A0013_angular_transfer import controls

def main():
    st=perf_counter();controls();p=1009
    # Put the two (complex Witt) normal directions at axes 4 and 9.
    # Tangent null momenta in two distinct nonorthogonal pairs.
    ps=(0,5,1,6);us=(4,4,9,9)
    blocks=[]
    for j,u in zip(ps,us):
        a=[[0]*32 for k in range(32)]
        for s in range(32):
            q=G['q_even']({j:1},{s:1},{(u,u):1},{})
            expect=G['gamma'](u,G['gamma'](j,{s:1}))
            assert {(v,k):Q(w,4) for k,w in expect.items() for v in (u,)}==q
            for k,v in expect.items():a[k][s]=v
        blocks.append(a)
    ranks=[int(nmod_mat(b,p).rank()) for b in blocks]
    allrows=sum(blocks,[]);M=nmod_mat(allrows,p);T,rank=M.transpose().rref()
    rows=[next(j for j in range(T.ncols()) if T[i,j]) for i in range(rank)]
    det=int(fmpq_mat([allrows[j] for j in rows]).det());assert ranks==[8]*4 and rank==32 and det
    D=chart()[0];pairs=list(combinations_with_replacement(range(5),2))
    A=fmpq_mat([[h[i]*h[j]*(1 if i==j else 2) for i,j in pairs] for h in D])
    R,r=A.rref();piv=[next(j for j in range(R.ncols()) if R[i,j]) for i in range(r)]
    ns=[]
    for j in range(15):
        if j in piv:continue
        v=[Q(0)]*15;v[j]=Q(1)
        for i,k in enumerate(piv):v[k]=-Q(str(R[i,j]))
        ns.append(v)
    rng=Random(30351)
    coeff=[rng.randrange(1,50) for v in ns]
    packed=[sum(c*v[k] for c,v in zip(coeff,ns)) for k in range(15)]
    gram=[[Q(0)]*5 for i in range(5)]
    for (i,j),x in zip(pairs,packed):gram[i][j]=gram[j][i]=x
    gr=fmpq_mat([[str(x) for x in row] for row in gram]);detg=str(gr.det());assert gr.rank()==5
    assert all(not sum(Q(x)*v*Q(y) for x,row in zip(h,gram) for v,y in zip(row,h)) for h in D)
    h,V,P=chart()
    gstar=[[Q(0) for y in range(5)] for x in range(5)]
    for i,v in enumerate(V[8]):gstar[i][4]+=v;gstar[4][i]+=v
    assert fmpq_mat([[str(x) for x in row] for row in gstar]).rank()==2
    for d,w in zip(D,P):
        lift=d+[d[4]*s for s in V[8]]+[0]
        assert list(w)==lift
    print(json.dumps(dict(four_null_gravitons=dict(ranks=ranks,combined=rank,integer_minor=det,
        row_indices=rows,tangent_momentum_axes=ps,normal_axes=us),
        rank_five_chart=dict(null_constraints_rank=r,allowed_Gram_dimension=15-r,example_Gram=[[str(x) for x in row] for row in gram],
        Gram_determinant=detg,screened_Gram=[[str(x) for x in row] for row in gstar],screened_rank=2),
        seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()
