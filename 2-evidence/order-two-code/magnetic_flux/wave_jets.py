"""Polarized formal jets with exact Gaussian-rational coefficients in 11D.

One zero-square label per input wave. Odd labels anticommute. A polynomial
maps (support mask << 1 | i-phase) to a rational coefficient. d_mu acts by
the total covariant plane momentum. No mass shell or conservation is imposed.
"""
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache

ONE={0:Q(1)}
IMAG={1:Q(1)}


def add(*polynomials):
    out=defaultdict(Q)
    for p in polynomials:
        for m,c in p.items():
            out[m]+=c
    return {m:c for m,c in out.items() if c}


def scale(poly, val):
    return {m:c*val for m,c in poly.items() if c*val}


def unit(mask,val=1,phase=0):
    return {2*mask+phase:Q(val)} if val else {}


class Waves:
    def __init__(self,momenta,odd=()):
        self.momenta=tuple(tuple(map(Q,p)) for p in momenta)
        if any(len(p)!=11 for p in self.momenta):
            raise ValueError("every wave has eleven momentum components")
        odd=tuple(odd)
        if len(odd)!=len(set(odd)) or any(i<0 or i>=len(self.momenta) for i in odd):
            raise ValueError("invalid odd wave labels")
        self.odd=sum(1<<i for i in odd)

    @lru_cache(maxsize=4096)
    def product_key(self,left,right):
        a,b=left>>1,right>>1
        if a & b:
            return None,0
        ao,bo=a & self.odd,b & self.odd
        neg=(left & right & 1)
        while ao:
            bit=ao & -ao
            neg+=(bo % bit).bit_count()
            ao-=bit
        return ((a|b)<<1)|((left^right)&1),(-1 if neg%2 else 1)

    def mul(self,x,y):
        out=defaultdict(Q)
        for a,v in x.items():
            for b,w in y.items():
                k,sign=self.product_key(a,b)
                if sign:
                    out[k]+=sign*v*w
        return {m:c for m,c in out.items() if c}

    def product(self,*parts):
        result=ONE
        for p in parts:
            result=self.mul(result,p)
            if not result:
                break
        return result

    @lru_cache(maxsize=4096)
    def momentum(self,mask):
        return tuple(sum(p[a] for j,p in enumerate(self.momenta) if mask&(1<<j)) for a in range(11))

    def d(self,axis,p):
        return {m:c*v for m,c in p.items() if (v:=self.momentum(m>>1)[axis])}

    def jets(self,axes,p):
        for a in axes:
            p=self.d(a,p)
        return p

def merge(*tensors):
    entries=defaultdict(list)
    for tensor in tensors:
        for indices,p in tensor.items():
            entries[indices].append(p)
    return {indices:v for indices,parts in entries.items() if (v:=add(*parts))}


def coefficient(tensor,key):
    return tensor.get(tuple(key),{})


def multiply_matrices(W,A,B):
    rows=defaultdict(list)
    for (j,k),v in B.items():
        rows[j].append((k,v))
    terms=defaultdict(list)
    for (i,j),v in A.items():
        for k,w in rows[j]:
            if p:=W.mul(v,w):
                terms[i,k].append(p)
    return {k:v for k,parts in terms.items() if (v:=add(*parts))}


def scalar_tensor(tensor,coefficient):
    return {indices:scale(p,coefficient) for indices,p in tensor.items() if coefficient}


def identity(dim=11):
    return {(a,a):ONE for a in range(dim)}


def frame_data(W,h):
    """Inverse e_a^mu and positive oriented determinant, with e=I+h."""
    if any(k>>1==0 for p in h.values() for k in p):
        raise ValueError("background frame is the identity; put fluctuations on positive labels")
    eye=identity()
    inverse=eye
    power=eye
    logdet={}
    for n in range(1,len(W.momenta)+1):
        power=multiply_matrices(W,power,h)
        if not power:
            break
        inverse=merge(inverse,scalar_tensor(power,(-1)**n))
        tr=add(*(v for (i,j),v in power.items() if i==j))
        logdet=add(logdet,scale(tr,Q((-1)**(n+1),n)))
    determinant=ONE
    term=ONE
    for n in range(1,len(W.momenta)+1):
        term=scale(W.mul(term,logdet),Q(1,n))
        if not term:
            break
        determinant=add(determinant,term)
    return merge(eye,h),inverse,determinant


def check():
    W=Waves([(1,0,0,0,0,0,0,0,0,0,0),(0,2,0,0,0,0,0,0,0,0,0),
             (0,0,3,0,0,0,0,0,0,0,0),(1,2,0,0,0,0,0,0,0,0,0)],(0,1))
    a,b,c,d=[unit(1<<i) for i in range(4)]
    assert W.mul(a,b)==scale(W.mul(b,a),-1) and not W.mul(a,a)
    assert W.d(1,W.mul(a,b))==scale(W.mul(a,b),2)
    assert W.mul(IMAG,IMAG)==scale(ONE,-1)
    h={(0,0):c,(0,1):c,(1,0):d,(1,1):d}
    e,inv,det=frame_data(W,h)
    assert multiply_matrices(W,e,inv)==identity()==multiply_matrices(W,inv,e)
    assert det==add(ONE,c,d)
    return True

if __name__=='__main__':
    print(check())
