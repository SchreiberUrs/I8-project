"""Nilpotence-free counts in the local polynomial-symbol filtration.
The last example tests sharpness of the counting rules, not the CK tensors.
"""
from collections import defaultdict
from fractions import Fraction
from itertools import accumulate,product
from math import ceil,comb,factorial
import json


def put(mask,indices):
    """Left exterior multiplication in the written order."""
    sign=1
    for i in reversed(indices):
        if mask>>i&1: return 0,0
        if (mask&((1<<i)-1)).bit_count()%2: sign=-sign
        mask|=1<<i
    return mask,sign


def toy(angular=(1,0,0,1)):
    # r0..r6 followed by nine independent D rows for each of two loops.
    # b = (r0*y1 D01+r1 D23+r3*y2 D45+r4 D67+r6 D80)
    #       + r2 p_x d/dy1 + r5 p_y d/dy2. Two anticommuting D's mean
    # ordered left multiplication, and (r_i D D) is an odd symbol.
    shapes=[(0,0,1,1,0),(1,2,3,0,0),(3,4,5,0,1),(4,6,7,0,0),(6,8,0,0,0)]
    px,py,qx,qy=angular
    planes=[(px,py),(qx,qy),(px+qx,py+qy)]
    fixed=[7+i for i in (4,5,6,7)]+[16+i for i in (1,2,3,8)]
    fixedmask=sum(1<<i for i in fixed)
    states={(fixedmask,0,0,0):1}
    def rows(i,chain):
        return [7+i] if chain==0 else [16+i] if chain==1 else [7+i,16+i]
    for chain in [2,1,1,1,0,0,0]:
        updated=defaultdict(int)
        for (mask,y1,y2,degree),val in states.items():
            for ri,i,j,h1,h2 in shapes:
                for a,b in product(rows(i,chain),rows(j,chain)):
                    m,sg=put(mask,(ri,a,b))
                    if sg: updated[m,y1+h1,y2+h2,degree]+=sg*val
            for ri,n,coef,h1,h2 in [(2,y1,planes[chain][0],1,0),(5,y2,planes[chain][1],0,1)]:
                m,sg=put(mask,(ri,))
                if n and sg and coef: updated[m,y1-h1,y2-h2,degree+1]+=sg*n*coef*val
        states={key:v for key,v in updated.items() if v}
    return {d:v for (mask,y1,y2,d),v in states.items() if mask==(1<<25)-1 and y1==y2==0}


def bounds(j,n_chains=3,extra_b=0,extra_den=0):
    b=j+3+extra_b
    R=j+4
    total_order=2*b+R
    # Each lower-order contraction can distinguish at most two identical
    # top symbols; an external shift distinguishes only one.
    losses=ceil((b-n_chains)/2)
    n=total_order-18-losses
    return dict(j=j,lines=j+3,loop_R=R,total_differential_order=total_order,
                required_normal_D=18,duplicate_cost=losses,hard_degree=n,
                even_integrated_degree=2*(n//2),offset_from_2d=2*(n//2)-2*(j+3+extra_den))


def scalar_control():
    # Convolution of three Euclidean propagator powers in d=11:
    # pi^d Gamma(a+b+c-d) product Gamma(d/2-a_i)
    # / [product Gamma(a_i) Gamma(3d/2-a-b-c)].
    # All half-integer gammas below remove one sqrt(pi); the net pi is 12.
    def halved_gamma(n):
        # Gamma(n+1/2) divided by sqrt(pi).
        return Fraction(factorial(2*n),4**n*factorial(n))
    a,b,c,d=2,5,5,11
    assert all(2*k<d for k in (a,b,c))
    assert all(2*(u+v)>d for u,v in ((a,b),(a,c),(b,c))) and a+b+c>d
    coeff=Fraction(factorial(a+b+c-d-1),factorial(a-1)*factorial(b-1)*factorial(c-1))
    for k in (a,b,c):
        coeff*=halved_gamma((d-1)//2-k)
    coeff/=halved_gamma((3*d-1)//2-a-b-c)
    assert coeff==Fraction(1,2016)
    return dict(d=d,line_powers=[a,b,c],overall_UV_degree=2*d-2*(a+b+c),
                subgraph_UV_degrees=[d-2*(u+v) for u,v in ((a,b),(a,c),(b,c))],
                exact_integral="pi^12/(2016*p^2)",coefficient=str(coeff),
                derivation="two convergent Euler beta integrals; unnormalised d^11k d^11l")


def main():
    four=bounds(4)
    assert four["hard_degree"]==2 and four["offset_from_2d"]==-12
    min_sectors=[]
    for a in range(8):
        for b in range(9):
            if a+b==11:
                # a b1DD's, b loop R1's. Each unsplit chain symbol may
                # appear only once in the exterior algebra. D1+D2 is one
                # chain. Thus all three unsplit symbols must be b1DD.
                if a<=3: min_sectors.append([a,b,7-a])
    assert min_sectors==[[3,8,4]]
    toys={str(q):toy(q) for q in ((1,0,0,1),(0,1,1,0),(1,1,1,1),(1,0,1,0),(0,1,0,1))}
    diag=[toy((u,u,v,v)).get(2,0) for u,v in [(1,0),(0,1),(1,1),(2,3)]]
    assert diag==[0,0,1,6]
    # The extracted r^7 monomial uses exactly two momentum factors.
    # The first three samples prove the homogeneous polynomial is u*v.
    print(json.dumps(dict(quadratic_projection_samples=diag,ordinary_cubic=[bounds(j) for j in range(4,9)],
                          four_point_minimal_r11=min_sectors,
                          minimal_sector_hard_momenta=0,
                          one_extra_different_b_and_den=bounds(4,n_chains=4,extra_b=1,extra_den=1),
                          scalar_control=scalar_control(),toy_order_witness=toys),indent=2))


if __name__=="__main__":
    main()
