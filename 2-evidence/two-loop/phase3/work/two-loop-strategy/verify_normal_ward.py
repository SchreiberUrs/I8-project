"""Rational checks for the one-normal polarized section and Ward contraction."""
from collections import defaultdict
from fractions import Fraction as F
from math import comb, factorial
from functools import lru_cache


@lru_cache(None)
def section(h, x_degree):
    """Coefficient dictionary in [u,w,v] for sigma(x^a y^(2h-a))."""
    result = {}
    for u_degree in range(h+1):
        w_degree = x_degree-2*u_degree
        v_degree = h-u_degree-w_degree
        if min(w_degree,v_degree) < 0:
            continue
        coefficient = comb(h,u_degree)*comb(h-u_degree,w_degree)*(2**w_degree)
        result[u_degree,w_degree,v_degree] = F(coefficient,comb(2*h,x_degree))
    return result


def shift(accumulator, data, shift_key, coefficient):
    for key,value in data.items():
        new_key = tuple(x+y for x,y in zip(key,shift_key))
        accumulator[new_key] += coefficient*value


def check_section(h, i, a, b):
    """q sigma(P)-sigma(qP) equals the determinant times the second derivative."""
    j = 2*h-i
    diff = defaultdict(F)
    for key, shift_i, coefficient in [((1,0,0),2,a*a),((0,1,0),1,2*a*b),
                                     ((0,0,1),0,b*b)]:
        shift(diff,section(h,i),key,coefficient)
        shift(diff,section(h+1,i+shift_i),(0,0,0),-coefficient)
    if h > 0:
        for new_i, coefficient in [(i,j*(j-1)*a*a),(i-1,-2*a*b*i*j),
                                   (i-2,b*b*i*(i-1))]:
            if not coefficient:
                continue
            c = F(coefficient,(2*h-1)*(2*h+1))
            shift(diff,section(h-1,new_i),(1,0,1),-c)
            shift(diff,section(h-1,new_i),(0,2,0),c)
    assert not any(diff.values())


@lru_cache(None)
def gaussian(i,j,xx,xy,yy):
    if i<0 or j<0 or (i+j)%2:
        return 0
    if not i and not j:
        return 1
    if i:
        return ((i-1)*xx*gaussian(i-2,j,xx,xy,yy)
                + j*xy*gaussian(i-1,j-1,xx,xy,yy))
    return (j-1)*yy*gaussian(0,j-2,xx,xy,yy)


def check_wick(h,i,a,b,cov):
    j = 2*h-i
    xx,xy,yy = cov
    g = lambda m,n: gaussian(m,n,xx,xy,yy)
    second = (a*a*j*(j-1)*g(i,j-2) - 2*a*b*i*j*g(i-1,j-1)
              + b*b*i*(i-1)*g(i-2,j))
    extra = a*a*g(i+2,j)+2*a*b*g(i+1,j+1)+b*b*g(i,j+2)
    variance = a*a*xx+2*a*b*xy+b*b*yy
    assert (2*h+1)*variance*g(i,j) == extra + (xx*yy-xy*xy)*second


if __name__ == "__main__":
    cases = 0
    for h in range(19):
        for i in range(2*h+1):
            for a,b in [(1,0),(0,1),(1,-1),(2,3)]:
                check_section(h,i,a,b)
                for covariance in [(2,1,3),(5,-2,2),(F(5,7),F(1,4),F(7,3))]:
                    check_wick(h,i,a,b,covariance)
                cases += 1
    print(f"{cases} polynomial section checks and {3*cases} Wick decompositions "
          "through normal rank 36, all exact.")

