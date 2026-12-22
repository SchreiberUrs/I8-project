"""A physical routed short-bubble / shifted-triangle period, independently controlled by angular integration."""
from fractions import Fraction as Q
from functools import cache
from itertools import permutations
import sys
from one_center_upper import COST,PAT,check_stop,pad
from bench_b21_join import WORK
sys.path.append(str(WORK))
from B21_three_periods import simplex_terms,sphere
from charged_killing_born import dot

def add(a,b):return tuple(x+y for x,y in zip(a,b))
def neg(a):return tuple(-x for x in a)
def make(hs,ii,jj,K,L,dk,dl,alpha):
    labels=[i for i,n in enumerate(PAT) for _ in range(n)];labels.remove(ii);labels.remove(jj)
    h=[tuple(pad(q)) for q in hs];terms=simplex_terms(0,0,0)
    assert all(a+b+c==7 for a,b,c in terms)
    assert dot(dk,dk)==dot(dl,dl)==dot(add(dk,dl),add(dk,dl))==0
    conservation=add(add(K,L),tuple(sum(n*v for n,v in zip(PAT,u)) for u in zip(*h)))
    assert not any(conservation),(alpha,conservation)
    def invariants(k,l,a,b):
        x=add(k,add(h[ii],h[a]));y=neg(add(l,add(h[jj],h[b])));u=add(x,neg(y))
        return (dot(x,x),dot(y,y),dot(u,u)),(2*dot(x,dk),-2*dot(y,dl),2*dot(u,add(dk,dl)))
    def period(x):
        return sum(v*x[0]**a*x[1]**b*x[2]**c for (a,b,c),v in terms.items())
    pair=None
    for a,b in dict.fromkeys(permutations(labels,2)):
        x,dx=invariants(K,L,a,b)
        if x[0] and x[1] and any(dx) and period(x):
            pair=(a,b);break
    if pair is None:return None,None
    ref,ds=invariants(K,L,*pair);at0=period(ref);assert sphere(0,0,0,*ref)==at0
    audit=dict(further_neutral_indices=pair,period_at_pole=str(at0),pole_mass_squares=[str(v) for v in ref],
               slopes=[str(y) for y in ds],integrated_family='scalar short bubble followed by shifted triangle, h=b=c=0')
    def evaluate(k,l,deriv):
        x,dx=invariants(k,l,*pair);assert dx==ds
        v=period(x)
        if not deriv:return v,None
        d=Q(0)
        for exp,c in terms.items():
            for j,e in enumerate(exp):
                if e and dx[j]:
                    q=c*e*dx[j]
                    for m,f in enumerate(exp):q*=x[m]**(f-int(m==j))
                    d+=q
        return v,d
    return evaluate,audit
