"""Independent massless p-integral evaluation of the two CJS CFF-theta marks."""
from A0005_form_theta import Poly,mono,const
from A0004_vacuum import half_gamma
from fractions import Fraction as F
from collections import Counter
from math import factorial as fac,comb
from itertools import product
from pathlib import Path
from hashlib import sha256
import json

K,R,L,S,M=[mono(i) for i in range(5)]
X=(R-K-1)*F(1,2)
Y=(L+1-S)*F(1,2)
Z=(M-K-L)*F(1,2)
delta=K*L-Z**2
gram=delta+2*Z*X*Y-K*Y**2-L*X**2
A,B=K+X,L-Y
N=delta+(L+Z)*X-(K+Z)*Y
different=560*(3*A*B*N+(A+B)*gram)

def outer(N,b):
    # First index N-d/2, second b. Only the simple pole is read.
    if b<=0 or N+b>11:
        return F(0)
    n=11-N-b
    assert 11-N>0
    return (F((-1)**n*fac(10-N),2*fac(n)*fac(b-1))*half_gamma(5-b)
            /(half_gamma(N-6)*half_gamma(16-N-b)))

def integral(a,b,c,e,m):
    # powers of K,R,L,S,M. At least one of K,R,L,S absent (or M removed).
    if m<=0:
        return F(0) # factorized tensor bubbles
    choices=[(a,b,c,e),(b,a,e,c),(c,e,a,b),(e,c,b,a)]
    a,b,c,e=next(v for v in choices if v[0]<=0)
    if b<=0:
        return F(0) # single q denominator after cancelling two sides
    u=-a
    out=F(0)
    # q=k+p, w=l-p. K=(q-p)^2, R=q^2, M=(q+w)^2, S=w^2, L=(w+p)^2.
    for i in range(u+1):
        for j in range(u-i+1):
            # (q^2)^i * (q.p)^j * (p^2)^(u-i-j)
            bq=b-i
            if bq<=0:
                continue
            f=F((-2)**j*fac(u),fac(i)*fac(j)*fac(u-i-j))
            for h in range(j//2+1):
                v=j-2*h
                n=bq+m-h+e
                coeff=(f*F(fac(j)*(-1)**v,fac(v)*4**h*fac(h))*
                  half_gamma(bq+m-6-h)*half_gamma(5+h-m)*half_gamma(5+h-bq+v)/
                  (fac(bq-1)*fac(m-1)*fac(10-bq-m+j)))
                # (w.p)^v = (L-S-1)^v / 2^v.
                for il in range(v+1):
                    for iw in range(v-il+1):
                        f2=F(fac(v)*(-1)**(v-il),2**v*fac(il)*fac(iw)*fac(v-il-iw))
                        out+=coeff*f2*outer(n-iw,c-il)
    return out

def main():
    total=F(0)
    counts=Counter()
    for ex,coef in different.items():
        powers=tuple(1-i for i in ex[:5])
        assert min(powers)<=0
        res=integral(*powers)
        counts['nonzero' if res else 'zero']+=1
        total+=coef*res
    assert total==F(7,70459852320),total
    print(json.dumps(dict(script_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
        original_numerator_monomials=len(different),irreducible_five_line_terms=0,
        bubble_pole_counts=dict(counts),different_edges_over_pi=str(total)),indent=2))
if __name__=='__main__':
    main()
