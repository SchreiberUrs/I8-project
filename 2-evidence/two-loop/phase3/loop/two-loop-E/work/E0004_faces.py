"""Sharpen the unconverted hard degree, enumerate degree-two candidates,
and test local UV Taylor coefficients at a nondegenerate Schwinger sector.
"""
from fractions import Fraction as F
from itertools import combinations_with_replacement,product
from math import factorial,ceil
import json

# r, original D, explicit p, pure-spinor derivative count on a full principal monomial
B={"b0":(0,1,1,0),"b1DD":(1,2,0,0),"b1Np":(1,0,1,1),
   "b2ND":(2,1,0,1),"b3NN":(3,0,0,2)}
R={"R0":(0,0,1,0),"R1":(1,1,0,0),"R2":(2,0,0,1)}


def candidates():
    out=[]
    for bs in combinations_with_replacement(B,7):
        for rs in combinations_with_replacement(R,8):
            ops=[B[b] for b in bs]+[R[r] for r in rs]
            m,d,p,n=map(sum,zip(*ops))
            assert m+d+2*p==37
            # Saturating degree two exhausts the order budget after two
            # contractions. Each must hit TWO b's, with four distinct ends.
            if "b3NN" in bs or "R2" in rs or n>2: continue
            cliff=2-n
            if d-2*cliff!=18 or p+cliff!=2: continue
            nb=len([b for b in bs if B[b][1]>0 and B[b][3]==0])
            if nb<2*cliff: continue
            assert m==15
            out.append(dict(b={b:bs.count(b) for b in B if b in bs},
                            R={r:rs.count(r) for r in R if r in rs},N_hits=n,DD_hits=cliff))
    assert out
    return out


def heat(s):
    # 3,3,1 edges with (scalar component of) external offsets on one fixed
    # common routing. Every Schwinger parameter is positive. Other
    # spacetime components can be zero for this polynomial check.
    rows=[((1,0),t,k*s) for t,k in [(1,0),(2,2),(1,-1)]]
    rows+=[((0,1),t,k*s) for t,k in [(2,0),(1,3),(3,1)]]
    rows+=[((1,1),2,-2*s)]
    a=sum(t*c[0]**2 for c,t,q in rows);b=sum(t*c[0]*c[1] for c,t,q in rows)
    c=sum(t*z[1]**2 for z,t,q in rows);det=a*c-b*b
    v=[sum(t*z[i]*q for z,t,q in rows) for i in (0,1)]
    inv=[[F(c,det),F(-b,det)],[F(-b,det),F(a,det)]]
    mu=[-sum(k*w for k,w in zip(row,v)) for row in inv]
    H=sum(t*q*q for z,t,q in rows)+sum(i*j for i,j in zip(v,mu))
    assert H>=0 and det>0 and inv[0][1]!=0
    # At d=11, seven simple lines give T^(-5). A quadratic numerator
    # contributes another term with T^(-1). Extract the dT/T coefficients.
    one=(-H)**4/F(factorial(4))
    uv=inv[0][1]*(-H)**5/(2*factorial(5))+mu[0]*mu[1]*one
    return H,inv[0][1]/2,one,uv


def main():
    H,gauss,scalar,quad=heat(1)
    assert H and scalar and quad
    for s in (0,2,-3,F(1,2)):
        h,g,c,q=heat(s)
        assert (h,g,c,q)==(H*s**2,gauss,scalar*s**8,quad*s**10)
    shapes={}
    for lengths in [(3,3,1),(3,2,2),(4,2,1),(5,1,1)]:
        h=[7-n for n in lengths]
        shapes[str(lengths)]=dict(hard_edges=h,
            ordinary_11d_subdegrees_at_h2=[11-2*n+2 for n in h],
            doubled_line_hard_11d_at_h4=[11-2*(n+1)+4 for n in h],
            doubled_line_soft_11d_at_h4=[11-2*n+4 for n in h])
    # A T placed on an extra outer leg reduces the four-point quartic
    # cluster to a cubic j=3 one. Six outer/inner b's, seven loop Rs.
    j=3; remaining=2*(j+3)+(j+4)-ceil(j/2)
    assert remaining==17
    print(json.dumps(dict(saturated_two_power_candidates=candidates(),
                          quad_requires_effective_internal_r=15,external_T_max_original_D=remaining,
                          schwinger_test=dict(H=str(H),mixed_covariance=str(gauss),
                              scalar_log_coefficient=str(scalar),quadratic_log_coefficient=str(quad),
                              scaling_degrees=[8,10]),
                          hard_cycles=shapes),indent=2))


if __name__=="__main__":
    main()
