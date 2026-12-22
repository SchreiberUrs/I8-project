"""All four spinor slots of the local (xi,psi,psi,psi) strict Ward identity.
The 15 equality patterns of four orthonormal vector labels exhaust their
components by complex orthogonal covariance. Three independent derivative
assignments span the momentum-conserving one-derivative polynomial.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import lcm,prod
from B3_fierz import AX,ST,blade,billabel,eta
from B3_three_gravitini import evaluate

class Terms:
    """A linear combination of products of at most two spinor bilinears."""
    def __init__(self,d):
        self.d={m:v for m,v in d.items() if v}
    def __bool__(self):
        return bool(self.d)
    def __add__(self,r):
        if not r:return self
        if not self:return r
        d=Counter(self.d)
        d.update(r.d)
        return Terms(d)
    __radd__=__add__
    def __neg__(self):
        return self*(-1)
    def __sub__(self,r):return self+(-r)
    def __rsub__(self,r):return (-self)+r
    def __truediv__(self,r):return self*Q(1,r)
    def __mul__(self,r):
        if not r or not self:return 0
        if isinstance(r,Terms):
            d=Counter()
            for m,v in self.d.items():
                for n,w in r.d.items():
                    d[tuple(sorted(m+n))]+=v*w
            return Terms(d)
        return Terms({m:v*r for m,v in self.d.items()})
    __rmul__=__mul__

@lru_cache(None)
def normalized(words):
    I=()
    sg=1
    for W in words:
        if len(set(W))!=len(W):
            return (),0
        for a in W:
            sg*=(-1)**sum(j>a for j in I)
            if a in I:
                sg*=eta(a)
                I=tuple(j for j in I if j!=a)
            else:
                I=tuple(sorted(I+(a,)))
    return I,sg
@lru_cache(None)
def pair(s,t,*words):
    I,sg=normalized(words)
    return Terms({((s,t,I),):sg}) if sg else 0
@lru_cache(None)
def entries(s,t,I):
    assert s!=t
    return tuple((((31^k)<<(5*s))+(j<<(5*t)),v*billabel(k)) for j,(k,v) in enumerate(blade(I)))
def tensor_zero(p):
    if not p:return 0
    denom=lcm(*(Q(v).denominator for v in p.d.values()))
    result=Counter()
    for (a,b),c in p.d.items():
        assert len({*a[:2],*b[:2]})==4
        w=int(c*denom)
        for key,sg in entries(*a):
            v=w*sg
            for other,tg in entries(*b):
                result[key+other]+=v*tg
    assert not any(result.values()),next(((k,v,denom) for k,v in result.items() if v),None)
    return len(p.d)
def patterns():
    for seq in product(range(4),repeat=4):
        if seq[0]==0 and all(seq[i]<=1+max(seq[:i]) for i in range(1,4)):
            yield seq

def main():
    rows=0
    expanded=0
    for a,b,c,q in patterns():
        for active in range(3):
            weights=tuple(int(i==active) for i in range(3))
            channels=evaluate(0,[(a,1),(b,2),(c,3)],q,weights,pair)
            expanded+=tensor_zero(sum(channels))
            rows+=1
    assert rows==45 and expanded>0
    # An independent scalar component, with no Fierz replacement for constant xi.
    test=evaluate(31,[(1,10),(8,8),(10,7)],4,(1,-1,0))
    assert test==tuple(Q(i,16) for i in (2,1,-1,-3,1,0,0))
    return dict(vector_orbits=15,momentum_basis=3,spin_dimension=32,
                strict_component_checks=rows*32**4,expanded_bilinear_terms=expanded,
                constant_parameter_terms_over_16=[2,1,-1,-3,1,0,0])

if __name__=="__main__":
    print(main())

