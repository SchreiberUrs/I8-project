"""Coefficientwise classical Weil recursion in physical component units.

The orthogonal extension to off-shell jets is part of the representative.
A single high-weight read can still require large exact linear algebra.
Physical input is the actual frame, three-form and gravitino, including all
their ordinary jets as represented by the wave or polarized Taylor algebra.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import cached_property,cache
from itertools import combinations_with_replacement
from spectral_fields import FieldBottom
from relative_physical import differential
from polarized_cochains import indexed,forward,linear
from torsion_functional import dual
from classical_superforms import *

def monomials(W,entries,k,repeated):
    keys=sorted(entries)
    def visit(lo,left,p,ix):
        if not left:
            yield tuple(ix),p
            return
        for n in range(lo,len(keys)):
            a=keys[n];v=W.mul(p,entries[a])
            if v:
                yield from visit(n if repeated else n+1,left-1,v,ix+[a])
    yield from visit(0,k,ONE,[])

def source(O,t,s):
    return O.W.mul(O.G4(t,s),characteristic_value(O.W,O.R(t,s)))

def engine(O):
    if not hasattr(O,'weil'):
        O.weil=Weil(O)
    return O.weil

class Weil:
    def __init__(self,O):
        self.O,self.W=O,O.W
        self.component=cache(self.component);self.residual=cache(self.residual)
    @cached_property
    def bottom(self):return FieldBottom(self.O)

    def evaluate(self,t,s,rows):
        W=self.W;tw=linear(W,forward(),t);result={}
        for n in rows:
            q=11-n
            if (n and not tw) or (q and not s):continue
            spin=list(monomials(W,s,q,True))
            for A,v in monomials(W,tw,n,False):
                for S,z in spin:
                    vz=W.mul(v,z)
                    if not vz:continue
                    c=self.component(A,S)
                    if c:result=add(result,W.mul(vz,c))
        return result

    def residual(self,A,S):
        p=len(A)
        def target(O,t,s):
            z=source(O,t,s)
            # D carries vector degree by -1,0,1,2. The unknown p+1 term
            # supplies the algebraic torsion on the left of the solve.
            rows=tuple(range(max(3,p-2),min(11,p)+1))
            def previous(g,u,v):return {0:engine(g).evaluate(u,v,rows)}
            d=differential(O,t,s,previous)
            return add(z,scale(d.get(0,{}),-1))
        return indexed(self.O,A,S,target)

    def component(self,A,S):
        if len(A)+len(S)!=11 or tuple(sorted(set(A)))!=A or tuple(sorted(S))!=S:
            raise ValueError('expected ordered eleven-form monomial')
        if len(A)<3:return {}
        if not (self.O.h or self.O.C or self.O.psi or self.O.F or self.O.curl or self.O.connection_curvature):
            return {}
        if len(A)==3:return self.bottom.three(A,S)
        if len(A)==4:return self.bottom.four(A,S)
        row,_=dual(A,S)
        coeff=add(*(scale(v,Q(str(c))) for (B,T),c in row.items() if (v:=self.residual(B,T))))
        # The physical algebraic torsion is -i V/8.
        return im(self.W,coeff,8)

def pullback(O,dx):
    # dx carries ordinary odd coframe probes disjoint from the field labels.
    t=total((a,O.W.mul(dx[mu],y)) for (mu,a),y in O.e.items() if mu in dx)
    return engine(O).evaluate(t,O.psi_value(t),range(3,12))
