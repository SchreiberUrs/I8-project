"""External control and polarization of a saturated CK four-point word.

Exact massless kinematics, transverse three-form states, two projective
annihilator directions, and all sixteen four-derivative tensors.
"""
from fractions import Fraction as F
from itertools import combinations,permutations,product
from math import prod
import json
from E0003_contact import AX,BASIS,SIG,blade,dot,mv,pairing,rref
from E0003_sources import determinant
from E0004_barred import setup,parity
from E0004_plucker import run as angular_control

ROUTINGS={"planar":((1,0),(1,0),(0,1),(0,1)),
          "nonplanar":((1,0),(1,0),(0,1),(1,1))}


def vector(axes):
    return [axes.get(i,0) for i in AX]


def kinematics():
    raw=[(3,4,5),(-3,-4,5),(4,-3,-5),(-4,3,-5)]
    # Rational 3-5 Lorentz boost of the incoming positive-energy pair
    # and outgoing negative-energy pair in the recorded split real frame.
    P=[vector({3:F(5*x+4*t,3),4:y,5:F(4*x+5*t,3)}) for x,y,t in raw]
    assert all(dot(p,p)==0 for p in P) and not any(map(sum,zip(*P)))
    assert all(dot(P[i],P[j]) for i,j in combinations(range(4),2))
    return P


def test():
    l,bar,eta,_,m,_,_=setup(2,False)
    P=kinematics()
    coeff=[[F(x)/F(eta) for x in mv(m,[SIG[i]*v[i] for i in AX])] for v in P]
    _,basis=rref(m,11)
    assert len(basis)==2
    # Components at the pivot indices are independent coordinates on im(m).
    coords=[[v[i] for i in basis] for v in coeff]
    assert len(rref(coords,2)[1])==2
    minors=[determinant([coords[i],coords[j]]) for i,j in combinations(range(4),2)]
    assert all(minors)
    # Physical C waves: leading -Y^aY^bY^c C_abc/8. The four polarizations
    # are separately transverse, their field strengths are nonzero, and
    # each external R0 has a live leading wave component.
    pol=[(0,1,2),(0,6,7),(1,6,10),(2,7,10)]
    waves=[]
    for k,(p,idx,coef) in enumerate(zip(P,pol,coeff)):
        assert all(p[i]==0 for i in idx)
        assert any(x for i,x in enumerate(p) if i not in idx)
        Y=[[pairing(l,blade((i,),e)) for e in BASIS] for i in idx]
        _,piv=rref(Y,32)
        assert len(piv)==3
        live=F(-3,4)*determinant([[v[j] for j in piv] for v in Y])
        assert live and any(coef)
        waves.append(dict(leg=k+1,C=list(idx),theta_slots=list(piv),leading=str(live),
                          R0_nonzero_component=next(str(live*c) for c in coef if c)))
    # General multilinear kernel K in (im bar M)^tensor4: it suffices to
    # test each component. Koszul signs are the signs of the four homogeneous
    # odd background waves in a common order, including their sources.
    per=list(permutations(range(4)))
    rows=[]
    for word in product(range(2),repeat=4):
        terms=[parity(pi)*prod(coords[pi[i]][word[i]] for i in range(4)) for pi in per]
        assert not sum(terms)
        rows.append(dict(indices=list(word),permutation_terms_nonzero=sum(bool(v) for v in terms),
                         labeled=str(terms[0]),signed_sum="0"))
    # Rank-four comparison: the determinant test would fail in four independent directions.
    assert sum(parity(pi)*prod(int(pi[i]==i) for i in range(4)) for pi in per)==1
    c=angular_control()
    assert c["off_plane_control"]["coefficient"]=="-384"
    return dict(routings=ROUTINGS,loop_chain_labels=[[1,0],[0,1],[1,1]],
                momentum_axes=[3,4,5],momenta=[[str(p[i]) for i in (3,4,5)] for p in P],
                dot_invariants=[str(dot(P[0],p)) for p in P[1:]],
                projected_2by2_minors=list(map(str,minors)),physical_forms=waves,
                provisional_labeled_tensor_tests=rows,rank4_control="1",
                one_b_off_plane=c["off_plane_control"],distinct_covariance_labels=["11","12","22"])


if __name__=="__main__":
    print(json.dumps(test(),indent=2))
