"""Direct Clifford expansion of the open supersymmetry-ghost, psi, F, H coefficient.
Removing i and using two labelled flux four-forms. A basis blade is specified by
a sorted tuple of contravariant gamma indices. The flux forms carry lower indices.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
from math import prod

def sign(word):
    return (-1)**sum(a>b for i,a in enumerate(word) for b in word[i+1:])
def eta(i):
    return -1 if i==0 else 1
def alt(word):
    return {} if len(set(word))!=len(word) else {tuple(sorted(word)):sign(word)}
def scale(d,x):
    return {a:v*x for a,v in d.items() if v*x}
def plus(*dicts):
    out=Counter()
    for d in dicts:
        out.update(d)
    return {a:v for a,v in out.items() if v}
def times(x,y):
    out=Counter()
    for a,v in x.items():
        for b,w in y.items():
            common=set(a)&set(b)
            sg=(-1)**sum(i>j for i in a for j in b)*prod(eta(k) for k in common)
            out[tuple(sorted(set(a)^set(b)))]+=v*w*sg
    return {a:v for a,v in out.items() if v}

def bar_flux(m,I):
    # -12 times the flux part of delta(bar psi_m).
    inner={} if m not in I else scale(alt(tuple(i for i in I if i!=m)),2*(-1)**I.index(m))
    return plus(scale(alt(I+(m,)),eta(m)),inner)

def pauli(m,n,J):
    # Coefficient of bar psi_m psi_n in the Pauli vertex, scaled by -8/i.
    rank_six=alt((m,)+J+(n,))
    if m==n or m not in J or n not in J:
        return rank_six
    rem=tuple(i for i in J if i not in (m,n))
    rank_two=scale(alt(rem),eta(m)*eta(n)*sign((m,)+rem+(n,)))
    return plus(rank_six,rank_two)

def stress(n,I,J):
    # Four times the coefficient of i*bar xi ... psi_n in the metric variation.
    out=Counter()
    if I==J:
        out[n,]-=prod(eta(i) for i in I)
    for left,right in ((I,J),(J,I)):
        if n not in left:
            continue
        rem=tuple(i for i in left if i!=n)
        for a in right:
            if rem==tuple(i for i in right if i!=a):
                out[a,]+=(-1)**(left.index(n)+right.index(a))*prod(eta(i) for i in left)
    return {a:v for a,v in out.items() if v}

def contraction(I,J,n):
    used=set(I+J+(n,))
    # Each untouched spacelike dummy gives the same word. Sum its multiplicity
    # at tr(g)=11 after removing the explicitly used axes, including any tilde axes.
    used.add(0)
    generic=max(used)+1
    msum=[]
    for m,weight in [(m,1) for m in used]+[(generic,11-len(used))]:
        pair=plus(times(bar_flux(m,I),pauli(m,n,J)),times(bar_flux(m,J),pauli(m,n,I)))
        msum.append(scale(pair,Q(weight,48)))
    return plus(scale(stress(n,I,J),Q(1,4)),*msum)

def cs(I,J,n,sigma=1):
    # Nonzero barred epsilon, with upper 0..10 orientation +1. Gamma_ab lower.
    word=(n,)+I+J
    if len(set(word))<9 or max(word)>10:
        return {}
    rem=tuple(i for i in range(11) if i not in word)
    return scale(alt(rem),-Q(sigma,4)*sign(word+rem)*prod(eta(i) for i in rem))

def physical(d,sigma=1):
    out=[]
    for a,v in d.items():
        if len(a)<=5:
            out.append({a:v})
        else:
            rem=tuple(i for i in range(11) if i not in a)
            sg=sigma*(-1)**((len(a)+1)*(len(a)+2)//2)*sign(a+rem)*prod(eta(i) for i in rem)
            out.append({rem:v*sg})
    return plus(*out)

def cases():
    # Tangent O(1,10) covariance: label orbit determined by incidence in I,J,
    # location of n, and location of the time direction (also possibly outside).
    for common in range(5):
        I=(0,1,2,3)
        J=tuple(range(common))+tuple(range(4,8-common))
        for n in range(9-common):
            used=sorted(set(I+J+(n,)))
            for time in used+[None]:
                perm={a:(0 if a==time else a+1) for a in used}
                a=tuple(sorted(perm[k] for k in I))
                b=tuple(sorted(perm[k] for k in J))
                yield a,b,perm[n]

def main():
    ncases=0
    for I,J,n in cases():
        k=contraction(I,J,n)
        expect=scale(alt((n,)+I+J),-Q(1,4))
        assert k==expect,(I,J,n,k,expect)
        for sig in (-1,1):
            assert not plus(physical(k,sig),cs(I,J,n,sig))
        ncases+=1
    I=(1,2,3,11)
    J=(4,5,6,12)
    n=7
    formal=contraction(I,J,n)
    assert formal and not cs(I,J,n)
    return dict(tensor_orbit_tests=ncases,spin_volume_choices=2,example=str(formal))

if __name__=="__main__":
    print(main())
