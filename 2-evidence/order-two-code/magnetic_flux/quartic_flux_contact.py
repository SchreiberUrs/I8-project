"""A symmetric, local representative of the pure-three-form quartic amplitude.

All tensor and momentum indices are lower coordinate indices in the flat
mostly-plus frame. The four-linear vertex is the complete polarization,
including the derivatives of the four independent flux slots.
"""
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, permutations
from math import prod
from component_laws import ETA,axes
from metric_flux import sign

def signature(mask):
    return prod(ETA[a] for a in axes(mask))

def stripped(F,axis):
    bit=1<<axis
    return {m^bit:(-1)**((m%(1<<axis)).bit_count())*x for m,x in F.items() if bit&m}

def scalar(F,G):
    return sum((signature(m)*x*G.get(m,0) for m,x in F.items()),Q())

def currents(F,G):
    """Mixed coefficient of the true classical frame and C Euler derivatives."""
    f=[stripped(F,a) for a in range(11)]
    g=[stripped(G,a) for a in range(11)]
    contraction=scalar(F,G)
    S={}
    for a in range(11):
        for b in range(11):
            x=ETA[a]*(scalar(f[a],g[b])+scalar(g[a],f[b]))
            if a==b:x-=contraction
            if x:S[a,b]=x
    T=defaultdict(Q)
    for m,x in F.items():
        for n,y in G.items():
            if m&n:continue
            complement=2047^(m|n)
            T[complement]+=sign(m,n)*sign(complement,m|n)*x*y
    return S,{m:x for m,x in T.items() if x}

def contract(left,right):
    S,T=left;U,V=right
    tr=sum((S.get((a,a),0) for a in range(11)),Q())
    # h_ij = (bar h_ij - eta_ij tr(bar h)/9) eta_j/2.
    metric=sum((x*(-ETA[a]*ETA[b]*S.get((a,b),0)+(tr/9 if a==b else 0))
                for (a,b),x in U.items()),Q())/2
    form=-sum((x*signature(m)*T.get(m,0) for m,x in V.items()),Q())
    return metric,form

def momenta_pair(p,q):
    return 2*sum((ETA[a]*x*y for a,(x,y) in enumerate(zip(p,q))),Q())

def vertex(k,F,r=2,lam_over_t=Q(1),parts=False):
    if len(k)!=4 or len(F)!=4 or r not in (1,2):
        raise ValueError('four flux slots and order one or two required')
    dots={(i,j):momenta_pair(k[i],k[j]) for i,j in permutations(range(4),2)}
    bil={ij:currents(*(F[i] for i in ij)) for ij in combinations(range(4),2)}
    amp=[Q(),Q()]
    for i,j,l,m in permutations(range(4)):
        N=contract(bil[tuple(sorted((i,j)))],bil[tuple(sorted((l,m)))])
        factor=dots[i,j]**(r-1)*(dots[i,l]*dots[i,m])**r
        for a in range(2):amp[a]+=factor*N[a]
    norm=lam_over_t**r*(Q(1) if r==1 else Q(3,10))/8
    return tuple(x*norm for x in amp) if parts else sum(amp)*norm

def flux(k,C):
    answer=defaultdict(Q)
    for m,x in C.items():
        for a,y in enumerate(k):
            bit=1<<a
            if y and not (bit&m):answer[m|bit]+=sign(bit,m)*y*x
    return {m:x for m,x in answer.items() if x}

def h7(k,F,r=2,lam_over_t=Q(1),indices=None):
    """Cubic polarized current in this representative after flux adjunction.

    Three arbitrary momenta and three arbitrary four-form values suffice.
    Independent Fourier slots provide the symbol of all ordered derivatives.
    """
    if len(k)!=3 or len(F)!=3:raise ValueError('three background slots required')
    ks=tuple(k)+(tuple(-sum(v) for v in zip(*k)),);forms=tuple(F)
    masks=(sum(1<<i for i in I) for I in combinations(range(11),4)) if indices is None else indices
    result={}
    for m in masks:
        if not 0<=m<=2047 or m.bit_count()!=4:raise ValueError('four-form tester mask')
        z=-sign(m,2047^m)*vertex(ks,forms+({m:Q(1)},),r,lam_over_t)
        if z:result[2047^m]=z
    return result
