"""Ten-dimensional diagonal heat coefficients for the open CJS ghost propagator."""
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
from itertools import permutations, product
from math import factorial, prod
from pathlib import Path
import crossed_corner as c
import oriented_symbols as o

HERE=Path(__file__).resolve().parent
INPUTS={"crossed_corner.py":"eea0a2924afc18a7a2e7d24f7dabe609c7613bcfb3ef97ba94af9afd3492252c",
        "oriented_symbols.py":"2a9b3eaa5fb14c019d2ef878f1bdc3e9ea10902d15e00b518d8fff95ab46fdee",
        "strict_cut.py":"d6989aa3e5f9b3520f95cdc95feb04b430a49da669ed5552e0fcd70ee0429302"}


def subtract(a,b):
    out=a.copy()
    o.add(out,b,-1)
    return out


def mass_sq(v):
    return o.dot(v,v)


def simplex(powers):
    return Q(prod(factorial(q) for q in powers),factorial(sum(powers)+len(powers)-1))


def two(momenta,forms):
    # Duhamel for H^2=(slash D+V)(slash D-V).
    p,h=momenta
    total=tuple(x+y for x,y in zip(p,h))
    shifts=((0,)*10,p,total)
    V,W=forms
    n=o.gamma(o.N)
    phi=mass_sq(total)
    result={}
    # One quadratic heat insertion, with two proper-time intervals.
    o.add(result,o.word(V,W,n),phi**4*simplex((4,4))/factorial(4))
    def linear(v,left,right):
        return subtract(o.word(o.slash(left),v),o.word(v,o.slash(right)))
    def relative(site,node):
        return tuple(x-y for x,y in zip(shifts[site],shifts[node]))
    for a,b in product(range(3),repeat=2):
        exps=[3,0,3]
        exps[a]+=1
        exps[b]+=1
        lv=linear(V,relative(0,a),relative(1,a))
        rw=linear(W,relative(1,b),relative(2,b))
        o.add(result,o.word(lv,rw,n),-phi**3*simplex(exps)/factorial(3))
    for axis in range(10):
        gamma=o.gamma(axis)
        lv=subtract(o.word(gamma,V),o.word(V,gamma))
        rw=subtract(o.word(gamma,W),o.word(W,gamma))
        o.add(result,o.word(lv,rw,n),o.signature[axis]*phi**4*simplex((4,0,4))/(2*factorial(4)))
    return result


# The following is fully independent of the six-propagator numerator and its simplex rule.
# The three indices specify unit blade vectors in the Witt representation e0..4, f0..4.
POL=((7,6,8),(9,7,5),(6,9,0),(5,7,6),(7,0,1))


@lru_cache(maxsize=None)
def interior(i,h,mask):
    flux=(i,)+POL[i]
    terms=[]
    for j,axis in enumerate(flux):
        if c.dot(axis,h):
            terms.append((2*(-1)**j,c.blade(flux[:j]+flux[j+1:],{mask:1})))
    return tuple(c.src.add(*terms).items())


def five(order):
    # Heat term with five linear insertions. Evolve integer barycentric polynomials
    # and take the exact monomial moments on the five-simplex.
    start=4
    coefficients={((),start):(-1)**start.bit_count()}
    for pos in range(4,-1,-1):
        i=order[pos]
        next_terms=defaultdict(int)
        for (monomial,mask),value in coefficients.items():
            for j in range(6):
                if j==pos:
                    continue
                sign=1 if j<pos else -1
                for axis in order[min(pos,j):max(pos,j)]:
                    for target,amplitude in interior(i,axis,mask):
                        key=(tuple(sorted(monomial+(j,))),target)
                        next_terms[key]+=sign*value*amplitude
        coefficients={k:v for k,v in next_terms.items() if v}
    return sum(v*simplex(tuple(labels.count(i) for i in range(6)))
               for (labels,mask),v in coefficients.items() if mask==3)


def main():
    for name,h in INPUTS.items():
        assert sha256((HERE/name).read_bytes()).hexdigest()==h
    p=(1,1)+(0,)*8
    h=(-1,1)+(0,)*8
    for pol in ((2,3,4),(3,4,5),(5,6,7)):
        forms=[o.word(o.slash(q),*(o.gamma(i) for i in a)) for q,a in ((p,(2,3,4)),(h,pol))]
        joined={}
        for momenta,vs in (((p,h),forms),((h,p),forms[::-1])):
            answer=two(momenta,vs)
            assert answer==o.shifted(momenta,vs)
            o.add(joined,answer)
        print("two-flux",pol,"joint",joined)
    answers={order:five(order) for order in permutations(range(5))}
    nonzero={p:q for p,q in answers.items() if q}
    assert nonzero=={tuple(range(5)):-Q(128,567)}
    print("five-flux, all orders",nonzero)


if __name__=="__main__":
    main()
