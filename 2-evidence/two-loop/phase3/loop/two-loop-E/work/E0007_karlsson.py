"""Spanning audit of the two restricted r^1 observations in Karlsson App. C."""
from fractions import Fraction as F
from itertools import permutations
import json
import numpy as np
from E0006_b_audit import AX,SP,S,C,GG,E,PAIRS,blade,alternator,form,fixture,make,sparse,rvec,pmatrix
from E0006_horizontal import kernel
from E0006_marked import two,metric

def build():
    l,b,_,p=fixture()
    B=two(b,b);M=two(l,l)*metric;eta=(M*B).sum()
    phase=np.array(S,dtype=np.int64)
    five=np.zeros((11,)*5,dtype=np.int64)
    from itertools import combinations
    for ix in combinations(AX,5):
        z=int(l@C@blade(ix)@l)
        if z:
            for tup in permutations(ix):
                sg,_=alternator(tup);five[tup]=sg*z
    ones=np.array([g@l for g in GG],dtype=np.int64)
    threes=np.zeros((11,11,11,32),dtype=np.int64)
    currents=np.zeros((11,11,32),dtype=np.int64)
    for i,j in permutations(AX,2): currents[i,j]=form((i,j))@l
    for ix in permutations(AX,3): threes[ix]=form(ix)@l
    eta_grad=sum((4*B[i,j]*S[i]*S[j]*(l@C@blade((i,j))) for i,j in PAIRS),np.zeros(32,dtype=object))
    kb=sum((B[i,j]*S[i]*S[j]*blade((i,j)) for i,j in PAIRS),np.zeros_like(E))
    base=C@kb@l
    rank,tangent=kernel([b@C@g for g in GG])
    assert rank==9 and len(tangent)==23
    # Fractions in this exact tangent basis have denominators at most two.
    from math import lcm
    rhos=[np.array([int(t*lcm(*(v.denominator for v in row))) for t in row],dtype=np.int64) for row in tangent]
    raw_parts=[];nongrad=[0,0,0];leg_halves=[0,0];maxbound=0
    # Add the published witness as an independently transcribed check.
    for n,r in enumerate(rhos+[np.asarray(fixture()[2],dtype=np.int64)]):
        P=two(b,r)*metric;Bd=B*metric
        L=np.asarray(Bd[:,:,None,None]*P[None,None,:,:]-P[:,:,None,None]*Bd[None,None,:,:],dtype=np.int64)
        # All raw products are over bounded integer arrays. This simple sum
        # bound dominates every contraction below and its partial sums.
        bound=16*11**5*int(np.max(np.abs(L)))*max(1,int(np.max(np.abs(five))))*max(4,int(np.max(np.abs(threes)))**2)
        maxbound=max(bound,maxbound);assert bound<2**60
        def ein(expr,*args): return np.einsum(expr,*args,optimize=True)
        A=-ein('abcd,an,bcdm->nm',L,ones,threes)
        jj=currents*phase[:,None,None]*phase[None,:,None]
        n1=6*ein('abcd,abcij,i,diu->ju',L,five,phase,currents)
        n2=2*ein('abcd,abcij,d,iju->du',L,five,phase,jj)
        n3=-2*ein('abcb,akcij,b,iju->ku',L,five,phase,jj)
        Au=rvec(A)*F(1,2*eta**2)
        us=[rvec(x)*F(1,6*eta**2) for x in (n1,n2,n3)]
        left=Au@base;right=Au.T@base
        leg_halves[0]+=int(any(left));leg_halves[1]+=int(any(right))
        assert not any(left-right)
        gd=[x@eta_grad for x in us]
        assert not any(sum(gd))
        for j,row in enumerate(gd): nongrad[j]+=sum(bool(v) for v in row)
        if n==len(rhos):
            z=make(l,b,rvec(r),p,'Karlsson')
            assert not (Au-z['A']).any() and not any(sum(p@x for x in us)-z['u'])
            raw_parts=[str(((-pmatrix(p)@kb)@(p@x))[7]*F(1,eta)) for x in us]
            assert sum(map(F,raw_parts))==F(-1,16)
            witness=dict(AgV=sparse(Au@z['g']@z['V']),ATgV=sparse(Au.T@z['g']@z['V']),
                         eta_derivative=str(p@sum(gd)),explicit_lambda_by_current=raw_parts,
                         numerator_total='-1/16',square_vector=sparse(z['W']))
    # Check the dimension of the Spin orbit of (lambda,[bar M]) on which
    # all the polynomial checks just made transform equivariantly.
    flat=[B[i,j] for i,j in PAIRS];pivot=next(i for i,x in enumerate(flat) if x)
    dirs=[]
    for ij in PAIRS:
        db=2*two(b,blade(ij)@b);q=[db[i,j] for i,j in PAIRS]
        dirs.append(list(blade(ij)@l)+[x-F(q[pivot],flat[pivot])*y for x,y in zip(q,flat)])
    orbit,_=kernel(dirs);assert orbit==38
    return dict(eta=int(eta),tangent_directions=23,momentum_axes=11,orbit_rank=orbit,
        int64_upper_bound=maxbound,DD_commutator_zero=True,
        separate_A_and_AT_nonzero_directions_including_witness=leg_halves,
        total_eta_derivative_zero=True,separate_current_eta_nonzero_entries_including_witness=nongrad,
        witness=witness)

if __name__=='__main__':
    print(json.dumps(build(),indent=2))
