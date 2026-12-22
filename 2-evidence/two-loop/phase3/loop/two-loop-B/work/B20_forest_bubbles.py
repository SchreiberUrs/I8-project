"""The actual O(epsilon) failure of finite-regulator multiplicativity on two pole-free tensor bubbles."""
import argparse
from fractions import Fraction as F
from math import factorial
from B20_pauli import half
from B20_projectors import coeffs,record


def angular(N,eps,cos_squared):
    r=N-2*eps
    a,b=coeffs(N,r)
    return a+2*b*cos_squared-(r/N)**2


def angle_integral_2(eps,cos2):
    # After the common rotation of the two vectors one angular term survives.
    # B((3-2eps)/2,1/2)/B((1-2eps)/2,1/2) is E[sin^2 theta].
    sin2=(1-2*eps)/(2-2*eps)
    cos2theta=1-2*sin2
    r=2-2*eps
    return r*r*cos2theta*cos2/8


def calculate():
    b=F(1,2)*half(-5)*half(5)**2/factorial(10)
    assert b==-F(1,245760)
    checks=[]
    for eps in map(F,('0','1/10','1/3','-1/5','1/7')):
        for ab2 in map(F,('0','1','9/25')):
            w=angular(2,eps,ab2);v=angle_integral_2(eps,2*ab2-1)
            assert w==v==eps*(1-eps)*(2*ab2-1)/2
            checks.append([str(eps),str(ab2),str(w)])
    c=b*b/2
    assert c==F(1,120795955200)
    return dict(one_tensor_bubble_covariance_over_pi_to_three_halves=str(b),
       formula='C(d,p)=1/2 Gamma(1-d/2) Gamma(d/2)^2 / Gamma(d) (p^2)^(d/2-1); this is the Gaussian covariance part at d=11.',
       signed_joint_minus_product_linear_over_pi_cubed=[str(c),str(-c)],
       product_power='(p^2 q^2)^(9/2)',
       directions=['same unit normal','orthogonal unit normals'],
       rational_angle_and_projector_controls=checks,
       conditional_factorization='Every subtracted one-loop tensor factor is finite at epsilon zero. Consequently this multiplier produces zero finite discrepancy in the two-loop Slavnov product; a remaining 1/epsilon in either proper factor would prevent that conclusion.')


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');arg=p.parse_args()
    z=calculate();record('B20-forest-bubbles',z,arg.verify);print(z['signed_joint_minus_product_linear_over_pi_cubed'])

