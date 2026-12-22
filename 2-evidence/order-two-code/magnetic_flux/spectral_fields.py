"""Field-valued trace and first two spectral primitives on arbitrary jet coefficients."""
from collections import defaultdict
from functools import cache,cached_property
from itertools import combinations
from fractions import Fraction as Q
from polarized_cochains import backward
from component_laws import add,scale,total,axes,convert_form
from spectral_bottom import blocks,flip,up
from weil_leading import remove,mu,sg
from torsion_functional import dual
from spinor_derivative import flux_variation,mixed_curvature
from wave_jets import multiply_matrices

def matrix_sum(W,A,B):
    return add(*(W.mul(v,B.get((j,i),{})) for (i,j),v in A.items()))

@cache
def numerical_curvature(I):
    return blocks({I:Q(1)},Q(1,6))

def curvature(W,F):
    result=defaultdict(list)
    for I,f in F.items():
        for t,M in numerical_curvature(I).items():
            for i,v in M.items():result[t].append((i,scale(f,v)))
    return {t:m for t,z in result.items() if (m:=total(z))}

class Trace:
    def __init__(self,W,R,B=None):
        self.W,self.R,self.B=W,R,R if B is None else B
        self.linearized=B is not None
        self.read=cache(self.read);self.pair=cache(self.pair);self.first=cache(self.first)
        self.divisors=cache(self.divisors)
    def divisors(self,S):
        return tuple((a,remove(S,a)) for a in sorted(set(combinations(S,2))) if a in self.R)
    def pair(self,a,b):
        return multiply_matrices(self.W,self.R[a],self.R[b]),matrix_sum(self.W,self.R[a],self.R[b])
    def first(self,h,a):
        return multiply_matrices(self.W,self.B[h],self.R[a]),matrix_sum(self.W,self.B[h],self.R[a])
    def read(self,S):
        W=self.W;pieces=[]
        if not self.B:return {}
        deg=len(next(iter(self.B)));factor=4 if self.linearized else 1
        for h in sorted(set(combinations(S,deg))):
            if h not in self.B:continue
            for a,t in self.divisors(remove(S,h)):
                BA,bt=self.first(h,a)
                for b,c in self.divisors(t):
                    if c not in self.R:continue
                    RR,tr=self.pair(b,c)
                    pieces.append(scale(add(matrix_sum(W,BA,RR),scale(W.mul(bt,tr),Q(-1,4))),factor))
        return add(*pieces)

@cache
def polarized_curl(a,b,m):
    curl={(a,b):{m:Q(1)}};out=[]
    for j in range(32):
        s={j:Q(1)}
        out.append((j,flux_variation(curl,s),mixed_curvature(curl,s)))
    return out

def make_mixed(W,R,curl):
    F=defaultdict(list);matrix=defaultdict(list)
    for (a,b),spin in curl.items():
        for m,c in spin.items():
            for j,f,B in polarized_curl(a,b,m):
                F[j].extend((I,scale(c,v)) for I,v in f.items())
                for (u,i,k),val in B.items():
                    matrix[u,j].append(((flip(i),k),scale(c,-up(i)*val/2)))
                    matrix[u,j].append(((flip(k),i),scale(c,up(k)*val/2)))
    B=defaultdict(dict)
    for (u,j),v in matrix.items():
        M=total(v)
        if M:B[u][j,]=M
    return ({u:Trace(W,R,M).read for u,M in B.items()},
            {j:Trace(W,R,curvature(W,total(f))).read for j,f in F.items()})

class FieldBottom:
    def __init__(self,O):
        self.O=O;W=O.W;self.W=W
        self.to_witt={(a,i):v for (i,a),v in backward().items()}
        f=convert_form(W,self.to_witt,O.F)
        self.F={axes(m):v for m,v in f.items()}
        self.R=curvature(W,self.F);self.X=Trace(W,self.R).read
        self.k=cache(self.k);self.z=cache(self.z)
    @cached_property
    def mixed(self):
        byspin=defaultdict(dict)
        for (a,b),parts in self.O.curl.items():
            for j,v in parts.items():byspin[j][(1<<a)|(1<<b)]=v
        curl=defaultdict(dict)
        for j,x in byspin.items():
            for m,v in convert_form(self.W,self.to_witt,x).items():curl[axes(m)][j]=v
        return make_mixed(self.W,self.R,curl)
    def k(self,A,S,j=None):
        read=self.X if j is None else self.mixed[1].get(j)
        if read is None:return {}
        weights,_=dual(A,S)
        return add(*(scale(v,Q(str(c))) for (_,t),c in weights.items() if (v:=read(t))))
    def z(self,A,S):
        X=self.mixed[0].get(A[0])
        return add(X(S) if X else {},*(self.k(A,remove(S,(j,)),j) for j in sorted(set(S))))
    def three(self,A,S):
        parts=[]
        for i,a in enumerate(A):
            B=A[:i]+A[i+1:]
            for t,v in mu(B).items():
                rest=remove(S,t)
                if rest is not None:
                    parts.append(scale(self.k((a,),rest),v*sg(B+(a,))))
        # g c^4 / t0 in the component normalization.
        return scale(add(*parts),Q(-1,4096))
    def four(self,A,S):
        weights,_=dual(A,S);gram=defaultdict(Q)
        # Pull the functional back through multiplication by G22 before
        # requesting physical derivatives. Many target coordinates coincide.
        for (B,T),c in weights.items():
            for i,a in enumerate(B):
                V=B[:i]+B[i+1:];sgn=sg(V+(a,))
                for t,v in mu(V).items():
                    rest=remove(T,t)
                    if rest is not None:gram[(a,),rest]+=Q(str(c))*sgn*v
        return scale(add(*(scale(self.z(*k),c) for k,c in gram.items() if c)),Q(-1,2048))
