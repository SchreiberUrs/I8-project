"""Off-shell mixed ghost marks on a Rarita line and its exact Pauli-divergence recurrence."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations,combinations_with_replacement
from hashlib import sha256
import ghost_mark_reduction as gm
v,pf,s,r,B,ct=gm.v,gm.pf,gm.s,gm.r,gm.B,gm.ct
filt=pf.bp.filt


def div(p,z):
    return s.add(*((c*p[r.dual(j//32)],{j%32:1}) for j,c in z.items()))


def tensor(z):
    return {j:{m:c for y,c in z.items() for k,m in [divmod(y,32)] if k==j}
            for j in {y//32 for y in z}}


def G(k,z,xi):
    return r.clean({sum(1<<i for i in I):ct.beta({xi:1},s.add(*((c,dict(r.blade(tuple(r.dual(i) for i in I),m)))
                   for m,c in z.items()))) for I in combinations(range(11),k)})


def variation(z,xi):
    H=defaultdict(Q); C={}
    for v,Z in tensor(z).items():
        for u,b in G(1,Z,xi).items():
            i=u.bit_length()-1; H[B.sym(v,i)]+=Q(b*(1+int(v==i)),4)
        C=s.add((1,C),(-Q(1,4),ct.exterior(G(2,Z,xi),{1<<v:1})))
    return r.clean(H),C


def Z(F,J):
    return s.add((Q(1,12),ct.gamma(F,filt.trace(J))),
                 *((Q(1,4),ct.gamma(ct.ins(v,F),z)) for v,z in tensor(J).items()))


def pauli(F,h,R,J):
    L=tuple(x-y for x,y in zip(R,h))
    Y=filt.prop(R,J)
    Jout=s.add(*((-Q(a,4),r.operate(Y,lambda j:r.vertex(B.items(f),j))) for f,a in F.items()))
    D=div(L,Jout)
    expect=s.add((gm.sq(R),Z(F,J)),(Q(1,12),ct.gamma(F,ct.gamma(gm.formvec(R),div(R,J)))))
    assert D==expect,(D,expect)


def checks(p,J,xi):
    z=filt.prop(p,J)
    H,C=variation(z,xi)
    d,_=pf.bp.gauge_defects(H,p)
    tr=filt.trace(J); P=gm.formvec(p); sl=ct.gamma(P,div(p,J)); rows=tensor(J)
    Y={}
    for v in range(11):
        spin=s.add((gm.sq(p),rows.get(v,{})),(-Q(2,9)*gm.sq(p),ct.gamma({1<<r.dual(v):1},tr)),
                   (1,ct.gamma({1<<r.dual(v):1},sl)))
        c=ct.beta({xi:1},spin)
        if c:Y[v]=c/4
    assert d==Y
    Z1=s.add(*((1,ct.exterior(G(1,x,xi),{1<<v:1})) for v,x in rows.items()))
    S=s.add((gm.sq(p),Z1),(-Q(gm.sq(p),9),G(2,tr,xi)),(-Q(1,3),G(2,sl,xi)))
    lhs=ct.exterior(P,gm.ins(p,C))
    assert s.add((4,lhs))==ct.exterior(P,S),(lhs,ct.exterior(P,S))


if __name__=="__main__":
    assert sha256((pf.HERE/"ghost_mark_reduction.py").read_bytes()).hexdigest()=="629202265b8be5ed58c5ea31f6140696add45501c5723b10a3f59e457648c5b7"
    ps=[tuple(map(Q,v)) for v in ((2,-1,3,1,-2,1,-3,4,2,1,-1),(0,-2,1,3,2,1,-1,2,0,-2,3))]
    h,states,_=v.hc.row(0,0,0)
    for i in (0,6,8):
        H=h[i]+(0,)*6; F=s.derivative(H,states[i][1],1)
        for R in ps:
            for j in range(352): pauli(F,H,R,{j:Q(1)})
    J={j:Q((13*j-3)%19-9) for j in range(352)}
    for p in ps:
        for xi in range(32): checks(p,J,xi)
    print("2112 off-shell Pauli divergence columns and 64 paired diffeo/form ghost checks",flush=True)

