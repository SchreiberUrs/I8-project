"""A hard KK source with a local supersymmetry ghost and an internal vector-spinor source index.

Take the rank-three gamma projection at both endpoints of psi_y^* D_y epsilon.
The two quantum lines after varying the inverse frame are a graviton and a three-form.
"""
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement
from math import factorial
import numpy as np

D=11
NORMAL=10
TRIPLE=(0,1,2)
FORMS=list(combinations(range(D),3))
METRICS=list(combinations_with_replacement(range(D),2))
FIDX={x:i for i,x in enumerate(FORMS)}
HIDX={x:i for i,x in enumerate(METRICS)}


def signed(seq):
    if len(set(seq))!=len(seq):return None,0
    return tuple(sorted(seq)),(-1)**sum(x>y for i,x in enumerate(seq) for y in seq[i+1:])


def vertices():
    # Integer map after stripping 1/12 = (-8/288)*3!*(-1/2).
    z=np.zeros((D,len(METRICS),len(FORMS)),dtype=np.int64)
    for slot,a in enumerate(TRIPLE):
        for j in range(D):
            h=HIDX[tuple(sorted((a,j)))]
            inds=[NORMAL,*TRIPLE]
            inds[slot+1]=j
            if len(set(inds))<4: continue
            for place,x in enumerate(inds):
                form,sign=signed(inds[:place]+inds[place+1:])
                z[x,h,FIDX[form]]+=(-1)**place*sign
    return z


def de_donder():
    def delta(i,j):return int(i==j)
    return np.array([[9*(delta(i,k)*delta(j,l)+delta(i,l)*delta(j,k))-2*delta(i,j)*delta(k,l)
                    for k,l in METRICS] for i,j in METRICS],dtype=np.int64)


def reduced_gram(v):
    # Cross-check with the explicit 66-component de Donder trace and 165 elementary form lines.
    p=de_donder()
    M=np.zeros((D,D),dtype=np.int64)
    for i in range(D):
        b=p@v[i]
        for j in range(D):
            M[i,j]=np.sum(v[j]*b)
    ix=[u for u,(a,b) in enumerate(METRICS) if a==b]
    iy=[u for u,(a,b) in enumerate(METRICS) if a!=b]
    for i in range(D):
        for j in range(D):
            same=18*np.sum(v[i,ix]*v[j,ix])+9*np.sum(v[i,iy]*v[j,iy])
            trace=2*np.dot(np.sum(v[i,ix],axis=0),np.sum(v[j,ix],axis=0))
            assert same-trace==M[i,j]
    assert np.all(M==np.diag(np.diag(M)))
    return [Q(int(x),18*12**2) for x in np.diag(M)]


def coefficient(gram,axis):
    # Equal-mass bubble. The differentiated tangential moment, shift x*P, and k_y^2 term
    # are taken through P^10. Each has KK weight -2 before the common tower and circle volume.
    tangent=-Q(factorial(5),2*factorial(11))
    directed=Q(factorial(6),factorial(11))
    normal=2*tangent
    # Two different source marks, two orientations in the trace through the mixed bosonic block.
    return -(tangent*sum(gram[:10])+directed*gram[axis]+normal*gram[10])


def unshifted_moment(r,power):
    # In D=10, a/(ell^2+m^2)^j with 2r labelled l-indices gives
    # Gamma(j-5-r)/(2^r Gamma(j)) for each pairing. m=1 on this check.
    assert power>5+r
    return Q(factorial(power-6-r),2**r*factorial(power-1))


def wick_counts(indices):
    from collections import Counter
    from math import prod
    degrees=Counter(indices).values()
    if any(d%2 for d in degrees):return 0
    return prod(prod(range(1,d,2)) for d in degrees)


def direct(gram,axis):
    from math import comb
    s=Q(0)
    for k in range(6):
        # In the shifted denominator (2 ell.P+P^2)^(5+k), select 2k ell.P factors.
        c=(-1)**(5+k)*comb(5+k,2*k)*2**(2*k)
        j=7+k
        for i,val in enumerate(gram):
            word=[axis]*(2*k)+([i,i] if i<10 else [])
            s+=val*c*wick_counts(word)*unshifted_moment(len(word)//2,j)
    return -s


def certificate():
    gram=reduced_gram(vertices())
    local={}
    for axis in (0,1,2,3,4,9):
        val=coefficient(gram,axis)
        assert val==direct(gram,axis) and val
        local[str(axis)]=str(val)
    assert local['0']!=local['3']
    return {"source":"rank-three projected psi_y^* epsilon at each of two marked endpoints",
            "gamma_projection":"unit coefficient of Gamma^(012) inside delta psi_y; rank-five word has zero trace pairing",
            "inverse_frame_source_coefficient":"1/12",
            "graviton_components":len(METRICS),"three_form_components":len(FORMS),
            "diagonal_momentum_sewing":[str(g) for g in gram],
            "coefficient_of_transfer_squared_to_fifth":local,
            "units":"R*zeta(2)/(pi*(4*pi)^5), unit de Donder and three-form propagator numerators, positive Euclidean F^2",
            "scope":"two psi^* epsilon h C vertices in the hard determinant; the remaining pairings and canonical matching are separate"}


if __name__=='__main__':
    import json
    print(json.dumps(certificate(),indent=2))

