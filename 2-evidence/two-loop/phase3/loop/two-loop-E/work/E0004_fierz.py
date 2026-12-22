"""Full ambient coefficient checks for the translation lift and membrane syzygy.
All 32 commuting spinor variables appear; the third gamma word has the bare
C Gamma^abc matrix convention of E0002's regular ghost projector.
"""
from collections import defaultdict
import json
import E0003_contact  # registers the local frozen A0016 module before E0002 imports
from E0002_ghost import AXES,SPIN,gamma_coeff,metric
from itertools import combinations


def run(k=10):
    actual,first,second,syzygy=[defaultdict(int) for _ in range(4)]
    def multiply_lm(target,A,B,k):
        for (l,m),a in A.items():
            for (n,t),b in B.items():
                target[tuple(sorted((l,m,n)))+(t,)]+=k*a*b
    for a,b in combinations(AXES,2):
        multiply_lm(actual,gamma_coeff((a,b),'lambda'),gamma_coeff((a,b,k),'mixed'),4*metric((a,b,k)))
    for i in AXES:
        multiply_lm(first,gamma_coeff((i,),'lambda'),gamma_coeff((i,k),'mixed'),metric((i,k)))
        if i==k: multiply_lm(second,gamma_coeff((i,),'lambda'),gamma_coeff((),'mixed'),metric((i,)))
        for p,c in gamma_coeff((i,),'lambda').items():
            for q,d in gamma_coeff((i,k),'lambda').items():
                syzygy[tuple(sorted(p+q))]+=metric((i,k))*c*d
    support=set(actual)|set(first)|set(second)
    assert all(actual[t]+16*first[t]+20*second[t]==0 for t in support)
    assert not any(syzygy.values())
    assert any(first.values()) and any(second.values()) and any(actual.values())
    return dict(output_axis=k,spinor_dimension=len(SPIN),all_ambient_coefficients=True,
                monomials_in_union=len(support),syzygy_quartic_monomials=len(syzygy),
                raw_qV_coefficients=[-16,-20],lift_coefficients=[-1,-10],
                corrected_F_coefficient=16,f_M=0)


if __name__=="__main__":
    print(json.dumps([run(k) for k in AXES],indent=2))
