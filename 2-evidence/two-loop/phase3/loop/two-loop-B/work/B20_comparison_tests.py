"""Exact obstructions to inferring a local BV comparison from physical cuts and factorization alone."""
import argparse
from fractions import Fraction as F
from math import factorial
from B20_projectors import record


def omega(x,y):
    # Q[t]/(1+t+t^2): a non-real spurious divisor in the binary Mandelstam plane.
    a,b=x;c,d=y
    return a*c-b*d,a*d+b*c-b*d


def run():
    z=(0,0);one=(1,0);t=(0,1);u=(-1,-1)
    s2=one;t2=omega(t,t);u2=omega(u,u)
    assert tuple(x+y+w for x,y,w in zip(s2,t2,u2))==z
    assert omega(t,u)==one
    for t0 in (-3,-1,0,1,4):
        c=-1-t0
        assert 1+t0*t0+c*c==2*(t0*t0+t0+1)>0
    for channel in ((0,1,-1),(1,0,-1),(1,-1,0)):
        a,b,c=channel;assert a*b*c==0 and a*a+b*b+c*c>0
    # Ten derivatives of z^9 log(z/mu^2). A jet at relative weight eighteen
    # would be a degree-nine polynomial in z and have zero tenth derivative.
    power=9;log_coefficient=1;ordinary=0
    for _ in range(10):
        log_coefficient,ordinary=power*log_coefficient,power*ordinary+log_coefficient
        power-=1
    assert (power,log_coefficient,ordinary)==(-1,0,factorial(9))
    gauges=[]
    for v in ((1,2,-1,1),(0,1,3,-2),(2,-1,1,3)):
        p=list(v)+[0]*7;t2=sum(x*x for x in p)
        matrix=[[t2*(i==j)-a*b for j,b in enumerate(p)] for i,a in enumerate(p)]
        assert all(sum(a*b for a,b in zip(row,p))==0 for row in matrix)
        gauges.append([t2,len(matrix)])
    return dict(cut_free_test='(stu)^4/(s^2+t^2+u^2)^3 is crossing symmetric, homogeneous of degree six, has zero residue at each physical four-point factorization, and has an unphysical complex pole.',
       spurious_divisor=dict(minimal_polynomial=[1,1,1],s2_plus_t2_plus_u2_at_divisor=list(z),stu_at_divisor=list(one)),
       off_shell_example='In free Maxwell theory add hbar^2 times integral A*_mu f(-Box) partial^mu c with f(z)=z^9 log(z/mu^2). It has zero physical particle amplitudes and equal full lower data. The Maxwell Noether identity gives sD=0. It changes an off-shell antifield-ghost kernel nonlocally and violates the local extension hypothesis.',
       source_kernel_tenth_derivative=str(factorial(9))+'/z',maxwell_symbol_checks=gauges)


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--verify',action='store_true');arg=parser.parse_args()
    data=run();record('B20-comparison-tests',data,arg.verify);print(data['spurious_divisor'],data['source_kernel_tenth_derivative'])

