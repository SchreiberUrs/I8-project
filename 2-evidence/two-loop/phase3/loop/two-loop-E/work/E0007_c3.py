"""Read Karlsson (C.3a,b) as open spinor tensors, in the E6 Clifford convention."""
import json
from fractions import Fraction as F
from itertools import product
import numpy as np
from E0006_b_audit import (AX, E, C, GG, S, PAIRS, blade, form, pairform,
                            dot_eta, lower, fixture, make, rvec, sparse, pmatrix)
from E0006_horizontal import kernel

def slash(two):
    return sum((2*n*blade(ij) for ij,n in lower(two).items()), np.zeros_like(E))

def direct(l,B,P,M,p):
    # Independent ordered Einstein sum, including the printed pair alternation.
    row=np.zeros(32,dtype=object)
    for (a,b),m in M.items():
        if not m:continue
        for (c,d) in PAIRS:
            ell=F(B[a,b]*P[c,d]-P[a,b]*B[c,d],2)*S[a]*S[b]*S[c]*S[d]
            if not ell:continue
            for (i,j),n in lower(B).items():
                if n:
                    # The three two-form pairs freely range over both orders.
                    row+=8*m*ell*n*(l@C@blade((c,d))@pmatrix(p)@blade((i,j)))
    return row

def build():
    l,b,r,p=fixture()
    B=pairform(b,b,2);M=pairform(l,l,2);eta=dot_eta(M,B);X=slash(B)
    zero=np.zeros(32,dtype=object)
    _,tb=kernel([b@C@g for g in GG])
    from math import lcm
    rs=[rvec([int(t*lcm(*(v.denominator for v in x))) for t in x]) for x in tb]
    nonzero=0
    for j in AX:
        pp=np.eye(11,dtype=int)[j];g=GG[j]
        for c in AX:
            bc={d: (B[c,d] if c<d else -B[d,c] if d<c else 0)*S[c]*S[d] for d in AX}
            # Both spinor indices left open; a common index-lowering form cancels.
            left=2*bc[j]*S[j]*X
            right=sum((n*GG[d]@g@X for d,n in bc.items() if n),np.zeros_like(E))
            assert np.array_equal(left,right)
        assert not (X@g@X).any()
        for rr in rs:
            P=pairform(b,rr,2);Y=slash(P)
            rhs=(l@C@Y@g@X)*F(eta,2)
            lhs=rhs-(l@C@X@g@X)*F(dot_eta(M,P),2)
            assert not any(lhs-rhs)
            nonzero+=int(any(rhs))
    def probe(rr):
        P=pairform(b,rr,2);rhs=(l@C@slash(P)@pmatrix(p)@X)*F(eta,2)
        lhs=direct(l,B,P,M,p)
        assert np.array_equal(lhs,rhs)
        return rhs
    w=probe(r);assert w[5]==32768 and w[16]==65536 and np.count_nonzero(w)==2
    assert not any(probe(b))
    square=make(l,b,r,p,'Karlsson')['W']
    assert any(w@pmatrix(p)) and square[7]==F(-1,16)
    return dict(eta=eta,momentum_squared=6,C3a_open_end_checks=121,C3b_tangent_momentum_checks=len(rs)*11,
        C3b_nonzero_open_rows=nonzero,independent_ordered_C3b_row=sparse(w),
        C3b_row_times_slashp=sparse(w@pmatrix(p)),radial_control=sparse(probe(b)),
        full_square_witness=str(square[7]))
if __name__=='__main__': print(json.dumps(build(),indent=2))
