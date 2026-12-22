"""Strict two-loop proper-time Ward terms for the Route-U ordered theta convention.

Each oriented tensor word below carries its original graded Wick contractions.
One slot is the chosen path. z_i has already been moved onto U**epsilon.
All residues are rational coefficients of pi/epsilon; the Ward mark supplies
one epsilon. Paths are k,l,k-l, matching A0004_tensor.moments.
"""
from dataclasses import dataclass
from fractions import Fraction as Q
from functools import cache
from math import comb,factorial
from collections import defaultdict
from A0004_tensor import radial,rising

@dataclass(frozen=True)
class WardWord:
    family:str
    path:int
    left:str
    paths:tuple
    right:str
    coefficient:Q

def theta_words():
    """The two families before a graded trace or equal-path permutation.
    T_transpose denotes the inherited graded transpose. P is K0/p^2.
    An endpoint’s second derivative of R is attached to its marked index.
    Factors inside a path are kept in their matrix multiplication order.
    """
    words=[]
    for i in range(3):
        for fam,left,path,right,sg in (
            ('endpoint','R2',('P','G'),'C',1),
            ('endpoint','C',('G','P'),'R2',1),
            ('split','C',('G','P','T','G'),'C',-1),
            ('split','C',('G','T_transpose','P','G'),'C',-1),
        ):
            chain=tuple(path if j==i else ('G',) for j in range(3))
            words.append(WardWord(fam,i,left,chain,right,Q(sg,12)))
    return tuple(words)

@cache
def mark_scalar(d,abc,path):
    if d%2!=1 or sum(abc)!=d+1 or len(abc)!=3 or not 0<=path<3:
        raise ValueError('expected three ordered powers summing to odd D+1 and a theta path 0,1,2')
    if min(abc)<=0:return Q(0)
    reduced=list(abc);reduced[path]-=1
    return Q(2,d)*radial(d,*reduced)

@cache
def wick_powers(m,n):
    """Powers and coefficients in strict Wick contraction of (u.k)^m(v.l)^n.
    The j-th cross pair contributes +(C/2U) u.v in k,l,k-l routing.
    """
    if min(m,n)<0:raise ValueError('negative tensor degree')
    if (m+n)%2:return ()
    r=(m+n)//2;out=[]
    for j in range(min(m,n)+1):
        if (m-j)%2:continue
        i,h=(m-j)//2,(n-j)//2
        w=Q(factorial(m)*factorial(n)*2**j,4**r*factorial(i)*factorial(j)*factorial(h))
        for s in range(i+1):
            for t in range(h+1):
                powers=(t,s,r-s-t)
                out.append(((i,j,h),powers,w*comb(i,s)*comb(h,t)))
    return tuple(out)

@cache
def moment(abc,m,n,path=None,symanzik_order=0):
    """Contract an ordinary or marked vacuum Taylor coefficient in Route-U units.
    Returns coefficients of (u^2)^i(u.v)^j(v^2)^h, suitable for polarization.
    Pinched lines factor into pole-free one-loop logarithmic slices.
    """
    dimension=11+2*symanzik_order
    if symanzik_order<0 or len(abc)!=3 or sum(abc)!=dimension+(m+n)//2+int(path is not None):
        raise ValueError('not the overall logarithmic Taylor slice')
    if min(abc)<1:return {}
    d=dimension+m+n;out=defaultdict(Q)
    for mon,cof,weight in wick_powers(m,n):
        eff=tuple(a+c for a,c in zip(abc,cof));z=weight
        for a,c in zip(abc,cof):z*=rising(a,c)
        out[mon]+=z*(radial(d,*eff) if path is None else mark_scalar(d,eff,path))
    return {mon:v for mon,v in out.items() if v}

def ward_coefficient(expand):
    """Evaluate an oriented source recursion after its numerator expansion.
    expand(word) yields (open tensor key, signed coefficient, powers, m,n, Symanzik order).
    Its signed coefficient contains the tensor contractions, Wick orientations
    and external Taylor coefficients. This layer applies the universal graph
    factor, Gaussian and marked residue exactly once.
    """
    result=defaultdict(Q)
    for word in theta_words():
        for key,coef,abc,m,n,order in expand(word):
            for harmonic,r in moment(tuple(abc),m,n,word.path,order).items():
                result[key,harmonic]+=word.coefficient*coef*r
    return {k:v for k,v in result.items() if v}

