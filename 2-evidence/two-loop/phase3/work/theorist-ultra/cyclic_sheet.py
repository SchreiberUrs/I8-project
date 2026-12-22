"""Exact cyclic-sheet pinch of the split D=11 scalar theta with powers (1,5,5)."""
from fractions import Fraction as Q
from itertools import permutations, product
from math import factorial


def rising(x,m):
    y=Q(1)
    for k in range(m):
        y*=x+k
    return y


def shape_coefficients(d):
    # Solve h(h-2) f'' + (d-1)(h-1) f'=-(d-2) at h=(r+s+c)/c.
    # Start with -log h. The finite sum enforces boundedness on h=2.
    residual={1:Q(d-3)}
    coeff={}
    for m in range(1,(d-3)//2+1):
        val=-residual.get(m,0)/(m*(m+2-d))
        coeff[m]=val
        residual[m]=0
        residual[m+1]=m*(d-3-2*m)*val
    assert not any(residual.values())
    return coeff


def tournament(x):
    # x=(sign_12,sign_23,sign_13) gives the oriented sign at each vertex.
    a,b,c=x
    apex=(a*c,-a*b,c*b)
    return sum(apex)


def main():
    coeff=shape_coefficients(11)
    assert coeff=={1:1,2:Q(3,7),3:Q(4,21),4:Q(2,35)}
    # Coefficient of the large-x log from three independent normalized Riesz transforms.
    # Gamma(11/2-n)/sqrt(pi) for n=1,5,5, and Gamma(11/2)/sqrt(pi).
    g=lambda n:rising(Q(1,2),5-n)
    from functools import reduce
    from operator import mul
    val=-2*reduce(mul,[g(n)/factorial(n-1) for n in (1,5,5)],Q(1))/g(0)
    assert val==-Q(1,1296)
    base=(2,3,5)
    cyclic=0
    for signs in product((1,-1),repeat=3):
        lengths=tuple(a*b for a,b in zip(base,signs))
        P=sum(lengths)
        assert (P==0)==(tournament(signs)==-3)
        cyclic+=not P
    assert cyclic==2
    print("shape coefficients",coeff,"log/normalized pi",val,"pinched sign choices",cyclic)


if __name__=="__main__":
    main()
