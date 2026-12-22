"""First associated-graded part in the conormal Y ideal of a physical C field.

We test the only term of (4.32) of arXiv:2305.19898v1 with one explicit
Y = lambda gamma theta. Four independent theta arguments lie in the
23-dimensional tangent and one is unrestricted. All momenta, fluxes and
spin frames are rational, in the split diagonal eleven-dimensional convention.
"""
from itertools import combinations, permutations
from functools import lru_cache
from fractions import Fraction as Q
import json
import numpy as np
from A0016_geometry import DIM, unit
from A0017_loop_measure import seq
from A0017_physical_cut import A, S, blade, charge_form


C=charge_form()
EYE=np.identity(32,dtype=np.int64)
PAIRS=list(combinations(A,2))
TRIPLE={(b,c,d):C@blade((b,c,d)) for b in A for c,d in PAIRS if b not in (c,d)}
PERMS=[(p,(-1)**sum(a>b for i,a in enumerate(p) for b in p[i+1:]))
       for p in permutations(range(4))]


def column(i):
    return EYE[:,i]


def tangent_basis(t):
    lam=column(0)+t*column(7)
    first=[lam]+[seq((i,10),lam) for i in range(5)]
    first += [seq(pair,lam) for pair in combinations(range(5),2)]
    angular=[i for i in range(32) if i.bit_count()==3 and (i&7).bit_count()==2]
    return lam,np.array(first+[unit(7)]+[unit(i) for i in angular],dtype=np.int64)


def parity(seq):
    return (-1)**sum(a>b for i,a in enumerate(seq) for b in seq[i+1:])


@lru_cache(None)
def curvature(flux):
    # Strip the overall 1/6 in (3.24) and sum over the ordered flux blade.
    blocks=[np.zeros((32,32),dtype=np.int64) for _ in PAIRS]
    for J,weight in flux:
        for block,(c,d) in zip(blocks,PAIRS):
            block+=weight*S[c]*S[d]*blade((c,d)+J)
            if c in J and d in J:
                indices=tuple(i for i in J if i not in (c,d))
                block+=2*weight*parity((c,d)+indices)*blade(indices)
    return blocks


def physical_flux(i,polarization):
    # p = e_i + e_(i+5) is null, and C has neither index.
    j=i+5
    assert len(set((i,j)+polarization))==5
    terms=[]
    for index in (i,j):
        word=(index,)+polarization
        terms.append((tuple(sorted(word)),S[index]*parity(word)))
    return tuple(terms)


def test_arguments(seed):
    rng=np.random.default_rng(seed)
    return (rng.integers(-1,2,(32,),dtype=np.int64),
            rng.integers(-1,2,(4,23),dtype=np.int64))


def component(t,seed,flux):
    lam,basis=tangent_basis(t)
    n,coefficients=test_arguments(seed)
    tangent=coefficients@basis
    lc=lam@C
    Y=np.array([lc@blade((a,))@n for a in A],dtype=np.int64)
    assert not any(np.any(lc@blade((a,))@tangent.T) for a in A)
    B=np.array([[S[a]*S[b]*(lc@blade((a,b))@lam) for b in A] for a in A])
    Z=np.array([[S[a]*S[b]*(lc@blade((a,b))@tangent.T) for b in A] for a in A])
    F=np.einsum('a,abi->bi',Y,Z)
    derivative=np.array([tangent@C@blade((a,))@n for a in A])
    assert np.array_equal(2*F,-B.T@derivative)
    assert all(not x for x in Y@B)
    R=[lc@block@tangent.T for block in curvature(flux)]
    total=0
    for h,(c,d) in enumerate(PAIRS):
        for b in A:
            if (b,c,d) not in TRIPLE:continue
            G=tangent@TRIPLE[b,c,d]@tangent.T
            assert not np.any(G+G.T)
            total+=sum(s*int(F[b,i])*int(R[h][j])*int(G[k,l]) for (i,j,k,l),s in PERMS)
    return total


def coefficients(values):
    from A0016_geometry import rref
    rows=[[i**j for j in range(len(values))]+[z] for i,z in enumerate(values)]
    rr,cols=rref(rows,len(values))
    assert cols==list(range(len(values)))
    return [v[-1] for v in rr]


def main():
    answers=[]
    for seed,idx,pol in ((17,0,(1,3,4)),(91,2,(1,4,8)),(531,3,(2,4,6))):
        flux=physical_flux(idx,pol)
        values=[component(t,seed,flux) for t in range(8)]
        co=coefficients(values)
        assert co[0]==0 and co[1] != 0
        assert sum(v*(-2)**j for j,v in enumerate(co))==component(-2,seed,flux)
        answers.append(dict(seed=seed,null_momentum_modes=[idx,idx+5],three_form=pol,
                            normal_line_polynomial=list(map(str,co)),
                            first_nonzero_order=next((j for j,a in enumerate(co) if a),None)))
    print(json.dumps(dict(restriction='one general spinor and four limiting smooth-cone tangents',
                          generator_identity='2 Y^a(n) Z_ab(v) = - B_ab (v gamma^a n)',
                          physical_three_form_cases=answers),indent=2))


if __name__=='__main__':
    main()
