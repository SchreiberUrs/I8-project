"""Engineering census and one common scalar moment for every projected raw term."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import factorial
import json
from A0018_profile import effective,finite


def endpoints():
    # Twice minus the engineering dimension of a positive primary descriptor.
    t={'D':2,'A':2,'S':1}
    counts=Counter();maxes={};internal_A=0
    types=('D','S','A')
    def budget(mom,pos):
        return 2-2*len(mom)+sum(t[k] for k in pos)-sum(t[k] for k in mom)
    for r,s in ((0,0),(0,1),(1,1),(1,2)):
        for lp in product(types,repeat=r):
            for rp in product(types,repeat=s):
                for lfree in product(('D','S'),repeat=r+1-s):
                    for rfree in product(('D','S'),repeat=s+1-r):
                        lc=rp+lfree;rc=lp+rfree
                        if (r and 'A' in lc) or (s and 'A' in rc):continue
                        ls=budget(lp,lc);rs=budget(rp,rc)
                        if min(ls,rs)<0:continue
                        external=''.join(sorted(lfree+rfree))
                        residual=ls+rs-2*(3-r-s)
                        assert residual==sum(t[k] for k in lfree+rfree)-2
                        if 'A' in lp+rp:
                            assert (r,s)==(0,1) and lc==('A',)
                            # Two physical derivatives on G_A can only be in A.
                            # The opposite U^A needs two form momenta, cost 4.
                            assert rs<=2
                            internal_A+=1
                            continue
                        counts[f'{r}{s}/{external}']+=1
                        maxes[external]=max(maxes.get(external,-100),residual)
    assert maxes=={'DD':2,'DS':1,'SS':0} and internal_A>0
    return dict(feasible_primary_species_assignments_before_tensor_zeros=counts,
                removed_internal_Gauss_assignments=internal_A,
                remaining_doubled_engineering_before_kernel_expansion=maxes,
                maximum_derivatives_on_contracted_kernels={'DD':1,'DS':0,'SS':0})


def profile():
    examples=[]
    for m in (0,1,3):
        weights=effective(m)
        derivative=Q(0)
        for a,b,c in product(weights,repeat=3):
            h=1/a+1/b+1/c
            coef=weights[a]*weights[b]*weights[c]/((a*b*c*h)**5*h**10*factorial(10))
            derivative+=coef/(a*h)
        assert derivative==finite(weights)/3
        examples.append([m,str(derivative/finite(weights))])
    ratio=finite(effective(0))/Q(1,3**15*factorial(10))
    # Construct the projected two-profile identity using independent abstract
    # values for the projected raw coefficient and for the matched target.
    tests=0
    for numerator in range(-6,7):
        for denominator in range(1,9):
            raw=Q(numerator,denominator)
            for target in (Q(-1),Q(0),Q(31,7)):
                C1=target-raw;C2=target-ratio*raw
                assert (C2-ratio*C1)/(1-ratio)==target
                tests+=1
    return dict(first_derivative_multiplier=examples,mixture_ratio=str(ratio),
                exact_two_profile_identity_tests=tests,coefficient_of_C2=str(1/(1-ratio)),
                coefficient_of_C1=str(-ratio/(1-ratio)))


if __name__=='__main__':
    print(json.dumps(dict(endpoints=endpoints(),profile=profile()),indent=2))
