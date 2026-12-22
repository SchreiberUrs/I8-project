"""Exact all-three-form one-loop pentagon cut of the physical gravitino.
Cubic Pauli vertex 24 and common couplings, i's, and the closed-loop sign stripped.
Only a cut numerator is evaluated. No loop integration.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
from math import prod
from pathlib import Path
import json
import sys

import numpy as np
try:
    from flint import fmpz_mat
except ImportError:
    # Reuse the read-only project runtime when python-flint is not globally installed.
    sys.path.insert(0, str(Path(__file__).resolve().parents[3] / 'work/order2-explicit/runtime-local'))
    from flint import fmpz_mat


SIG = (1,)*5 + (-1,)*5 + (1,)
AXES = range(11)
EYE = np.eye(32, dtype=np.int64)
ZERO = np.zeros_like(EYE)
POLS = ((2,8,9),(4,8,9),(2,4,10),(2,7,8),(3,4,9))
PLANE = (0,1,5,6)
COMPLEMENT = (2,3,4,7,8,9,10)


def vector(items):
    return tuple(items.get(i,0) for i in AXES)


def dot(a,b):
    return sum(s*x*y for s,x,y in zip(SIG,a,b))


def add(a,b):
    return tuple(x+y for x,y in zip(a,b))


def momenta(transverse):
    momenta4 = [(-4,0,0,-4),(5,0,-3,4),(2,0,0,-2),(0,1,0,1),(-3,-1,3,1)]
    ps = [vector(dict(zip(PLANE,[2*v for v in p]))) for p in momenta4]
    base = vector(dict(zip(PLANE,(-1,-5,3,-1))))
    ks = [add(base,transverse)]
    for p in ps:
        ks.append(add(ks[-1],p))
    assert ks.pop()==ks[0] and not any(dot(k,k) for k in ks+ps)
    assert all(dot(a,b) for a,b in combinations(ps,2))
    return ps,ks


def generator(a):
    g = ZERO.copy()
    for m in range(32):
        if a==10:
            g[m,m]=(-1)**m.bit_count()
        else:
            bit=1<<(a%5)
            sign=(-1)**(m&(bit-1)).bit_count()
            if a>=5 and not m&bit:
                sign=-sign
            g[m^bit,m]=sign
    return g


G = list(map(generator,AXES))


def slash(v):
    return sum((SIG[i]*x*G[i] for i,x in enumerate(v) if x),ZERO.copy())


@lru_cache(None)
def ordered_blade(a):
    w = EYE
    for i in a:
        w=w@G[i]
    return w


def antisym(a):
    if len(set(a))<len(a):
        return ZERO
    order=(-1)**sum(x>y for i,x in enumerate(a) for y in a[i+1:])
    return order*ordered_blade(tuple(sorted(a)))


def encode(block):
    return fmpz_mat(np.block(block).tolist())


def cut_projector(k,q):
    assert dot(q,q)==0 and (d:=dot(k,q))
    K, Q = slash(k),slash(q)
    # Use gamma_perp^a multiplied by d. Lower both vector indices on N.
    H = [d*G[a]-k[a]*Q-q[a]*K for a in AXES]
    assert max(int(np.max(np.abs(x))) for x in H) < 2**12
    assert int(np.max(np.abs(K))) < 2**12
    def block(a,b):
        t=d*int(a==b)*SIG[a]-k[a]*q[b]-q[a]*k[b]
        return SIG[a]*SIG[b]*(9*d*t*EYE-H[a]@H[b])@K
    return encode([[block(a,b) for b in AXES] for a in AXES]), 9*d*d


def pauli(p,pol):
    assert all(p[a]==0 for a in pol)
    flux=[((mu,)+pol,SIG[mu]*v) for mu,v in enumerate(p) if v]
    def block(a,b):
        answer=ZERO.copy()
        for indices,coefficient in flux:
            answer+=coefficient*antisym((a,)+indices+(b,))
            # The 12*Gamma^(2) term: two orders of the middle pair / 4! = 1/12.
            if a!=b and a in indices and b in indices:
                rest=tuple(t for t in indices if t not in (a,b))
                perm=(a,)+rest+(b,)
                sign=(-1)**sum(indices.index(x)>indices.index(y) for i,x in enumerate(perm)
                              for y in perm[i+1:])
                answer+=coefficient*sign*SIG[a]*SIG[b]*antisym(rest)
        return answer
    return encode([[block(a,b) for b in AXES] for a in AXES])


def cut(ps,ks,refs,vertices):
    result=None
    denominator=1
    for i,(k,ref) in enumerate(zip(ks,refs)):
        n,d=cut_projector(k,ref)
        denominator*=d
        corner=n*vertices[i]
        result=corner if result is None else result*corner
    return F(sum(int(result[j,j]) for j in range(352)),denominator)


def main():
    assert __debug__
    assert all(np.array_equal(G[a]@G[b]+G[b]@G[a], 2*SIG[a]*EYE if a==b else ZERO)
               for a in AXES for b in AXES)
    volume=ordered_blade(tuple(AXES))
    assert np.array_equal(volume, EYE) or np.array_equal(volume,-EYE)
    ps,ks=momenta(vector({2:3,7:5}))
    vertices=[pauli(p,pol) for p,pol in zip(ps,POLS)]
    candidates=[vector({a:1,b:s}) for a in (0,1) for b in (5,6) for s in (1,-1)]
    good=[[q for q in candidates if dot(k,q)] for k in ks]
    values=[cut(ps,ks,[g[i] for g in good],vertices) for i in (0,-1)]
    assert values == [F(16307453952)]*2, values
    print(json.dumps(dict(p=ps, k=ks, polarizations=POLS, volume_sign=int(volume[0,0]),
                          reference_invariance=list(map(str,values)),
                          odd_trace_length_parity=(5*1+5*0)%2),indent=2))


if __name__=='__main__':
    main()
