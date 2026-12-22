"""Equivariant finite section of the 11D algebraic torsion differential.

The five Witt pairs have gamma^+=exterior creation, gamma^-=contraction,
g^{+-}=1/2. Axis ten has gamma=(-1)^occupation. The spinor coefficient
basis is the 32 unit Fock occupations. Compact Hermitian norms make the
orthogonal section algebraic over the rationals in this basis.
"""
from functools import cache
from itertools import combinations,combinations_with_replacement
from math import factorial,prod
from collections import Counter
from fractions import Fraction as Q
from flint import fmpq_mat as M,fmpq
from check_sections import piv,sub
def gamma(a,m):
    if a==10:return m,1-2*(m.bit_count()%2)
    j=a//2;bit=1<<j
    if bool(m&bit)!=bool(a%2):return m,0
    return m^bit,(-1)**((m%bit).bit_count())
def charge(m):
    sg=1
    for j in reversed(range(5)):
        b=1<<j;sg*=(-1)**((m%b).bit_count()+int(bool(m&b)));m^=b
    return m,sg
@cache
def anti(ix,m):
    if not ix:return {m:Q(1)}
    # Repeated axes are excluded by construction. Opposite Witt axes need
    # the full alternating Clifford product even when the indices differ.
    result=Counter()
    for j,a in enumerate(ix):
        for k,v in anti(ix[:j]+ix[j+1:],m).items():
            c,s=gamma(a,k)
            result[c]+=(-1)**j*s*v/len(ix)
    return {k:v for k,v in result.items() if v}
@cache
def quad(ix):
    d=Counter()
    for col in range(32):
        for v,x in anti(tuple(ix),col).items():
            i,s=charge(v);d[tuple(sorted((i,col)))]+=s*x
    return {k:v for k,v in d.items() if v}
def wvec(a):return tuple(0 if a==10 or j!=a//2 else 2*(-1)**(a%2) for j in range(5))
def wspin(m):return tuple(1-2*((m>>j)&1) for j in range(5))
def weight(A,S):
    v=[0]*5
    for f,labels in ((wvec,A),(wspin,S)):
        for x in labels:v=[a+b for a,b in zip(v,f(x))]
    return tuple(v)
@cache
def spin_words(q,counts,lo=0):
    if any(v<0 or v>q for v in counts):return ()
    if not q:return ((),)
    result=[]
    force=sum((1<<j) for j,v in enumerate(counts) if v==q)
    allow=sum((1<<j) for j,v in enumerate(counts) if v)
    for m in range(lo,32):
        if m&force!=force or m&allow!=m:continue
        nxt=tuple(v-((m>>j)&1) for j,v in enumerate(counts))
        result.extend((m,)+tail for tail in spin_words(q-1,nxt,m))
    return tuple(result)
def basis(p,q,w):
    result=[]
    for A in combinations(range(11),p):
        off=weight(A,());nums=tuple(q-y+x for x,y in zip(off,w))
        if any(z%2 or z<0 or z>2*q for z in nums):continue
        result.extend((A,S) for S in spin_words(q,tuple(z//2 for z in nums)))
    return result
def norm(A,S):return Q(prod(factorial(n) for n in Counter(S).values()),2**sum(a!=10 for a in A))
def op(p,q,w):
    raw=basis(p+1,q-2,w) if q>=2 and p<11 else []
    tar=basis(p,q,w); lookup={x:i for i,x in enumerate(tar)}
    D=M(len(tar),len(raw))
    for k,(A,S) in enumerate(raw):
        for j,a in enumerate(A):
            for t,c in quad((a,)).items():
                coord=A[:j]+A[j+1:],tuple(sorted(S+t))
                i=lookup[coord];D[i,k]+=fmpq((-1)**j*c.numerator,c.denominator)
    return D,raw,tar
def solve(p,q,w,coefficient):
    D,raw,tar=op(p,q,w)
    y=M([[str(coefficient(A,S))] for A,S in tar]) if tar else M(0,1)
    # Independent rows of D give all constraints. Orthogonal projection
    # minimizes the compact norm on the source, including wedge and ghost factors.
    I=piv(D.transpose())
    if not I:
        if any(y.entries()):raise ValueError('target outside zero image')
        return {},dict(source=len(raw),target=len(tar),rank=0)
    B=sub(D,I,range(len(raw)));weighted=B.transpose()
    for i,(A,S) in enumerate(raw):
        d=norm(A,S)
        for j in range(len(I)):weighted[i,j]=weighted[i,j]*d.denominator/d.numerator
    x=weighted*(B*weighted).solve(sub(y,I,[0]))
    if D*x!=y:raise ValueError('torsion target outside image')
    return {raw[i]:Q(str(x[i,0])) for i in range(len(raw)) if x[i,0]},dict(source=len(raw),target=len(tar),rank=len(I))
