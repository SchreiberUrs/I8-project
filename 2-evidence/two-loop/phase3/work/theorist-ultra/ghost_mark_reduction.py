"""Bare rigid SUSY background marking a propagator: exact spin-FP denominator cancellations."""
from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
import raw_bos_diagonal as bd
v,ct,r,B,s,pf=bd.v,bd.ct,bd.r,bd.B,bd.s,bd.pf
bp=pf.bp


def formvec(p): return {1<<i:x for i,x in enumerate(p) if x}
def sq(p): return sum(c*p[r.dual(i)] for i,c in enumerate(p))
def ins(p,C): return s.add(*((c,ct.ins(i,C)) for i,c in enumerate(p) if c))
def ip(A,X): return sum(a*x*B.inner(i,j) for i,a in A.items() for j,x in X.items())


def compare_marks(p,H,C,xi):
    P=formvec(p); ep={xi:1}
    # Real stripped +p in the varied field strength and the superh convention of bottom_susy.
    c=ct.gamma(P,bp.filt.trace(s.superflux(s.derivative(p,C,1),xi)))
    rhs=s.add((-Q(sq(p),12),ct.gamma(C,ep)),
              (Q(1,12),ct.gamma(P,ct.gamma(ins(p,C),ep))))
    assert c==rhs
    g=ct.gamma(P,bp.filt.trace(s.superh(p,H,xi)))
    delta,_=bp.gauge_defects(H,p)
    rhs=s.add((-Q(sq(p)*bp.tr(H),8),ep),
              (Q(1,4),ct.gamma(P,ct.gamma({1<<i:c for i,c in delta.items()},ep))))
    assert g==rhs


def ward(F,L,R,C):
    Y=s.bos(C,F,L,R); H={j:c for j,c in Y.items() if j<0}
    delta,trans=bp.gauge_defects(Y,L)
    assert not trans
    f=s.derivative(R,C,1); em=ins(R,f)
    T=r.clean({i:-ip(ct.ins(r.dual(i),F),em) for i in range(11)})
    assert T==delta,(T,delta)
    return H,delta


if __name__=="__main__":
    h,slots,_=v.hc.row(0,0,0)
    R=tuple(map(Q,(2,-1,3,1,-2,1,-3,4,2,1,-1)))
    h0=h[6]+(0,)*6; L=tuple(a-b for a,b in zip(R,h0))
    F=s.derivative(h0,slots[6][1],1)
    C={k:Q((7*k+13)%17-8) for k in bp.allC}
    H={k:Q((11*k-19)%23-11) for k in bp.allH}
    for xi in range(32): compare_marks(L,H,C,xi)
    for k in bp.allC:
        ward(F,L,R,{k:Q(1)})
    # Any genuine external flux step gives an exactly transverse outgoing form even off shell.
    prev=h[2]+(0,)*6; RR=tuple(x+y for x,y in zip(R,prev))
    f=s.derivative(prev,slots[2][1],1)
    Z=s.bos(s.add((1,C),(1,H)),f,R,RR)
    C={j:c for j,c in Z.items() if j>0}; assert not ins(R,C)
    H,d=ward(F,L,R,C)
    D=r.clean({i:-sq(R)*ip(ct.ins(r.dual(i),F),C) for i in range(11)})
    assert D==d and D
    for xi in range(32): compare_marks(L,H,C,xi)
    print("all 32 spin-FP supervariations; 165 stress Ward columns; off-shell squared masses",sq(L),sq(R))

