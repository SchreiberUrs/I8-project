"""Evaluate arbitrary bidegree coefficients in the projective Witt coordinates.

All exterior probes are on the left of the existing wave or local-parameter
labels. Spin probes are commuting square-zero labels. Their multiplicity
factor converts polarization to the ordinary monomial convention.
"""
from local_spin_jets import JetWaves,parts
from classical_superforms import *
from fractions import Fraction as Q
from collections import Counter
from math import factorial
from functools import lru_cache

@lru_cache(None)
def forward():
    # t_witt^a = L^a_i t_physical^i .
    L={}
    for a in range(10):
        j=a//2
        if j==0:
            L[a,1]=unit(0,Q(1,2));L[a,0]=unit(0,Q((-1)**a,2))
        else:
            L[a,2*j]=unit(0,Q(1,2))
            L[a,2*j+1]=unit(0,Q((-1)**(a+1),2),1)
    L[10,10]=unit(0,-1)
    return L

@lru_cache(None)
def backward():
    B={(0,0):ONE,(0,1):unit(0,-1),(1,0):ONE,(1,1):ONE,(10,10):unit(0,-1)}
    for i in (2,4,6,8):
        B[i,i]=B[i,i+1]=ONE;B[i+1,i]=IMAG;B[i+1,i+1]=unit(0,-1,1)
    return B

def linear(W,M,t):
    return total((a,W.mul(c,t[i])) for (a,i),c in M.items() if i in t)

class Probes:
    def __init__(self,W,nvec,nspin):
        self.old=W;self.n=nvec+nspin;self.mask=(1<<self.n)-1
        oldodd=tuple(self.n+i for i in range(len(W.momenta)) if W.odd&(1<<i))
        self.W=W.prepend((True,)*nvec+(False,)*nspin) if hasattr(W,'prepend') else JetWaves(
            ((0,)*11,)*self.n+W.momenta,(*range(nvec),*oldodd))
        self.lifted_key=lru_cache(None)(self.lifted_key)

    def lifted_key(self,k):
        m,ph,tags=parts(self.old,k)
        return self.W.key(m<<self.n,ph,tuple((a+self.n,i,J) for a,i,J in tags))

    def tensor(self,d):
        return {i:{self.lifted_key(k):c for k,c in v.items()} for i,v in d.items()}

    def extract(self,p,factor):
        out={}
        for k,v in p.items():
            m,i,tags=self.W.parts(k)
            if m&self.mask!=self.mask:continue
            if any(a<self.n for a,_,_ in tags):raise ArithmeticError('unstripped local probe')
            rem=m>>self.n
            if isinstance(self.old,JetWaves):
                k0=self.old.key(rem,i,tuple((a-self.n,u,J) for a,u,J in tags))
            else:
                if tags:raise ArithmeticError('unstripped local derivative')
                k0=2*rem+i
            out[k0]=v/factor
        return out

def indexed(O,A,S,read):
    P=Probes(O.W,len(A),len(S));W=P.W
    flux=None if O.coordinate_flux is None else P.tensor(O.coordinate_flux)
    n=Classical(W,P.tensor(O.h),P.tensor(O.C),P.tensor(O.psi),flux)
    t=linear(W,backward(),{a:unit(1<<j) for j,a in enumerate(A)})
    st=total((i,unit(1<<(len(A)+j))) for j,i in enumerate(S))
    factor=prod(factorial(v) for v in Counter(S).values())
    return P.extract(read(n,t,st),factor)
