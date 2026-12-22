"""Finite equal-time Weyl-bracket pilot for a proposed Hamiltonian approach.

Only the flat Darboux scalar smearing and the brackets of two toy polynomials
are computed. No supergravity quantum constraint or anomaly is evaluated.
"""
from fractions import Fraction as Q
from itertools import product
from math import comb, factorial, prod
import json


def gaussian(scales,weight):
    # Spatial dimension ten. Strip (4*pi)^-10 from the Fourier transform
    # of three heat kernels at widths a*s, b*s, c*s.
    ans=[Q(0) for _ in range(13)]
    for a,b,c in product(scales,repeat=3):
        h=1/a+1/b+1/c
        main=weight[a]*weight[b]*weight[c]/(a*b*c*h)**5
        for j in range(len(ans)):
            ans[j]+=main*(-1)**j/(factorial(j)*h**j)
    return ans


def falling(i,k):
    return factorial(i)//factorial(i-k) if i>=k else 0


def derivative(f,g,n):
    # Monomial q^a p^b against q^c p^d in one canonical pair.
    a,b=f
    c,d=g
    return sum((-1)**k*comb(n,k)*falling(a,n-k)*falling(b,k)*
               falling(c,k)*falling(d,n-k) for k in range(n+1))


def main():
    one=gaussian([Q(1)],{Q(1):Q(1)})
    two=gaussian([Q(2)],{Q(2):Q(1)})
    mixed=gaussian([Q(1),Q(2)],{Q(1):Q(1,2),Q(2):Q(1,2)})
    finite=Q(1,3**15*factorial(10))
    assert one[10]==two[10]==finite and mixed[10]!=finite
    assert all(one[j]*Q(2)**(j-10)==two[j] for j in range(13))
    assert all(derivative((a,b),(c,d),3)==0
               for a,b,c,d in product(range(3),repeat=4) if a+b<=2 and c+d<=2)
    monomials=[((3,0),(0,3)),((2,1),(1,2))]
    coeff=[Q(-derivative(f,g,3),24) for f,g in monomials]
    assert coeff==[Q(-3,2),Q(1,2)]
    print(json.dumps(dict(spatial_dimension=10,contractions=3,smearing_time_power=-10,
             finite_momentum_degree=20,fourier_constant_stripped='(4*pi)^-10',
             single_heat_kernel_coefficient=str(finite),
             two_width_mixture_coefficient=str(mixed[10]),
             mixture_ratio=str(mixed[10]/finite),third_Weyl_monomial_controls=list(map(str,coeff)),
             interpretation='Flat coincidence moment and a Hamiltonian strategy pilot only.'),indent=2))


if __name__=='__main__':
    main()
