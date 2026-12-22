"""Universal rational slope projector on the theta orbit, and finite physical realizations."""
from fractions import Fraction as Q
from math import comb, prod


def p(z):
    return z*(1-z)


def A(m,z):
    assert 0<z<1
    coords=(z,1/z,1-z,1/(1-z),z/(z-1),(z-1)/z)
    return sum((1 if y>0 else -1)*y**m for y in coords)/6


def read_monomial(k):
    return Q(1) if k==0 else Q(comb(-2*k,-k),4) if k<0 else Q(0)


def polynomial_times_linear(poly,root):
    out=[Q(0)]*(len(poly)+1)
    for i,value in enumerate(poly):
        out[i]-=root*value
        out[i+1]+=value
    return out


def weights(M,nodes):
    points=[p(z) for z in nodes]
    assert len(set(points))==len(points)==M+M//2+1
    result=[]
    for j,x in enumerate(points):
        poly=[Q(1)]
        for h,y in enumerate(points):
            if h!=j:
                poly=polynomial_times_linear(poly,y)
        scale=x**M/prod(x-y for h,y in enumerate(points) if h!=j)
        result.append(scale*sum(c*read_monomial(i-M) for i,c in enumerate(poly)))
    return result


def main():
    # All moment identities on the entire finite Laurent space, not just A_m.
    for M in range(13):
        count=M+M//2+1
        nodes=[Q(i,2*count+1) for i in range(1,count+1)]
        w=weights(M,nodes)
        for j in range(-M,M//2+1):
            assert sum(c*p(z)**j for z,c in zip(nodes,w))==read_monomial(j)
        for m in range(-M,M+1):
            assert sum(c*A(m,z) for z,c in zip(nodes,w))==(0 if m else Q(1,3))
    # The strategy's minimal three-point solution for its two nonconstant orbit moments.
    old=(Q(-171,5),Q(3936,55),-Q(400,11))
    assert sum(old)==1
    assert [sum(c*A(m,z) for c,z in zip(old,(Q(1,3),Q(1,4),Q(1,5)))) for m in (1,2)]==[0,0]
    print("verified all Laurent and orbit moments for M=0..12")


if __name__=="__main__":
    main()
