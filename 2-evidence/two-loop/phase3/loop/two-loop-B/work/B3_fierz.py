"""Strict Fierz tests in a real split orthonormal frame of the complexified 11D algebra.
Each gamma blade is a signed permutation of the 32 exterior-algebra spinors.
The vector-polynomial checks contract three free spinor slots with one arbitrary
commuting spinor. Sparse integer coefficients are compared identically to zero.
"""
from collections import Counter,defaultdict
from functools import lru_cache
from itertools import combinations,permutations
from math import comb
import B2_charge_bridge as spin

AX=range(11)
ST=range(32)
def eta(i):
    return -1 if 5<=i<10 else 1
def vector(i,s):
    if i==10:
        return s,(-1)**s.bit_count()
    bit=1<<(i%5)
    return s^bit,(-1)**((s&(bit-1)).bit_count()+int(i>=5 and not s&bit))
@lru_cache(None)
def blade(I):
    if len(set(I))!=len(I):
        return ()
    out=[]
    for s in ST:
        k,v=s,1
        for i in reversed(I):
            k,sg=vector(i,k)
            v*=sg
        out.append((k,v))
    return tuple(out)
@lru_cache(None)
def billabel(t):
    right=tuple(i for i in range(5) if t>>i&1)
    left=tuple(i for i in range(5) if not t>>i&1)
    return spin.bil(left,right)
@lru_cache(None)
def symmetric(I):
    result=Counter()
    for j,(k,v) in enumerate(blade(I)):
        result[tuple(sorted((31^k,j)))]+=v*billabel(k)
    return tuple((p,q,w) for (p,q),w in result.items() if w)
def add_term(poly,I,J,w):
    if not w:
        return
    for j,(k,v) in enumerate(blade(I)):
        for p,q,t in symmetric(J):
            poly[k,*sorted((j,p,q))]+=w*v*t
def strict_fierz():
    for i in AX:
        for j in AX:
            for s in ST:
                x,a=vector(i,s)
                z,b=vector(j,x)
                y,c=vector(j,s)
                t,d=vector(i,y)
                assert t==z and a*b+c*d==2*int(i==j)*eta(i)
    # Trace completeness acts as 32 times the identity on every matrix unit.
    groups=defaultdict(list)
    for d in range(6):
        for I in combinations(AX,d):
            M=blade(I)
            key=tuple(k for k,v in M)
            groups[key].append(tuple(v for k,v in M))
    assert len(groups)==32
    for key,columns in groups.items():
        assert len(columns)==32
        for i in ST:
            for j in ST:
                assert sum(c[i]*c[j] for c in columns)==32*int(i==j)
    # (A.11)-(A.12) have an alternating four-index block. Complex-orthogonal
    # covariance transports the representative to every ordered distinct frame.
    a=(0,1,2,3)
    a11,a12=Counter(),Counter()
    for b in AX:
        add_term(a11,(b,),(b,)+a,eta(b))
        add_term(a12,a+(b,),(b,),-48*eta(b))
        for c in AX:
            add_term(a12,(b,c),(b,c)+a,24*eta(b)*eta(c))
    # Twice-linear/symmetric polarization of A.11 requires symmetrizing all four
    # spinor slots; contracting the fourth with B(x,-) also checks this explicitly.
    for perm in permutations(a):
        sg=spin.sign(perm)
        add_term(a12,perm[:3],perm[3:],-16*sg)
        add_term(a12,perm[:2],perm[2:],24*sg)
    assert not any(a12.values()),next(((k,v) for k,v in a12.items() if v),None)
    p=Counter()
    for (k,j,l,m),v in a11.items():
        p[tuple(sorted((31^k,j,l,m)))]+=24*v*billabel(k)
    for perm in permutations(a):
        for x,y,t in symmetric(perm[:2]):
            for r,s,v in symmetric(perm[2:]):
                p[tuple(sorted((x,y,r,s)))]+=-3*spin.sign(perm)*t*v
    assert not any(p.values()),next(((k,v) for k,v in p.items() if v),None)
    # A.13 has two orbits: b separate, or b equal to a member of its three-block.
    A=(0,1,2)
    for b in (0,3):
        p=Counter()
        B=(b,)+A
        for c in AX:
            for d in AX:
                w=eta(c)*eta(d)
                add_term(p,(c,d),B+(c,d),w)
                add_term(p,B+(c,d),(c,d),-w)
            add_term(p,(c,), B+(c,),2*eta(c))
            add_term(p,B+(c,),(c,),-2*eta(c))
        add_term(p,A,(b,),8)
        for perm in permutations(A):
            add_term(p,(b,)+perm[:2],perm[2:],-4*spin.sign(perm))
        assert not any(p.values()),(b,next(((k,v) for k,v in p.items() if v),None))
    return dict(completeness_matrix_entries=32**4,A11_spinor_components=comb(35,4),
                A12_spinor_components=32*comb(34,3),A13_spinor_components=2*32*comb(34,3))
if __name__=="__main__":
    print(strict_fierz())
