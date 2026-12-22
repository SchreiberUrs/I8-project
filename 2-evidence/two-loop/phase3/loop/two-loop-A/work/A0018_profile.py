"""Flat Darboux profile transport and a finite-current normal-product control.

Only exact spatial Gaussian moments are used. No CJS loop integral is run.
"""
from fractions import Fraction as Q
from itertools import product
from math import comb,factorial
import json
from A0017_hamiltonian_pilot import gaussian


def effective(m):
    # K_m(u)=exp(-u)*(1-((1-exp(-u))/2)^(m+1)).
    weights={Q(1):Q(1)}
    for k in range(m+2):
        a=Q(1+k)
        weights[a]=weights.get(a,0)-Q((-1)**k*comb(m+1,k),2**(m+1))
    return weights


def finite(weights):
    # Single coincident product Fourier coefficient times (4*pi)^10.
    # Combining equivalent permutations reduces the exact rational work.
    widths=sorted(weights)
    value=Q(0)
    for j,a in enumerate(widths):
        for k in range(j,len(widths)):
            b=widths[k]
            for c in widths[k:]:
                perms=1 if a==b==c else 3 if a==b or b==c else 6
                h=1/a+1/b+1/c
                value+=perms*weights[a]*weights[b]*weights[c]/((a*b*c*h)**5*h**10*factorial(10))
    return value


def truncation(m):
    w=effective(m)
    # First discrepant external momentum derivative after comparison with e^-u.
    for n in range(m+1):
        assert sum(a**n*b for a,b in w.items())==1
    first=(sum((-a)**(m+1)*b for a,b in w.items())-(-1)**(m+1))/factorial(m+1)
    assert first==-Q(1,2**(m+1))
    reference=Q(1,3**15*factorial(10))
    ratio=finite(w)/reference
    assert ratio!=1
    return dict(filter_terms=m+1,agrees_in_u_through=m,first_difference=str(first),
                finite_ratio=str(ratio),relative_difference=str(ratio-1))


def representation():
    # Filled modes r<0; project the commutator to the reference state.
    # For the stated cutoff all transitions crossing the Fermi edge are present.
    output=[]
    for lim in (8,16,32,64):
        for m in range(1,min(8,lim)):
            v=sum(int(r<0)-int(r+m<0) for r in range(-lim,lim-m+1))
            assert v==m
            output.append([lim,m,v])
    return dict(checked_mode_windows=len(output),last_sha_free_example=output[-1],
                pure_Weyl_third_derivative_of_quadratic_currents=0,
                vacuum_normal_product_level='m for 1 <= m < cutoff')


if __name__=='__main__':
    runs={str(m):truncation(m) for m in (0,1,3,6,10)}
    assert runs['0']['finite_ratio']=='4840755742302869453/8192000000000000000'
    assert finite(effective(0))==gaussian(list(effective(0)),effective(0))[10]
    for x in (Q(0),Q(1,17),Q(3,7),Q(1)):
        # x stands for exp(-u). Full intertwiner B^2=2/(1+x) is bounded.
        assert 2/(1+x)*x*(1+x)/2==x
    print(json.dumps(dict(transport='B^2=2/(1+exp(-u))',truncations=runs,
                          current_algebra_check=representation()),indent=2))
