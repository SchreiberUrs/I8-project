"""Multilinear HHFF action seagull and flat gamma-trace of the HF rigid spin transformation."""
from functools import lru_cache
from collections import defaultdict
from itertools import combinations_with_replacement
from fractions import Fraction as Q
import hard_bare_positions as pos
cs,bm,hp,raw,s,r,B,ct=pos.cs,pos.bm,pos.hp,pos.raw,pos.s,pos.r,pos.B,pos.cs.ct

def tensor(z):
    if z>=0:return ()
    i,j=B.sym_indices(z)
    return ((i,j,1),(j,i,1)) if i!=j else ((i,j,1),)

def trace(H):
    return sum(c for a,b,c in H if a==r.dual(b))

def comp(H,K):
    return tuple((a,d,x*y) for a,b,x in H for c,d,y in K if b==r.dual(c))

def action(H,F):
    z=defaultdict(int)
    for a,b,c in H:
        for f,k in F.items():
            for t,d in B.interior(b,B.items(f)):
                m,sg=B.wedge((a,)+B.items(t))
                if sg:z[m]+=sg*c*k*d
    return r.clean(z)

def fluxvar(F,H):
    return s.add((2,action(H,F)),(-trace(H),F))

def ip(F,G):
    return bm.gm.ip(F,G)

def quartic(F,G,H,T):
    # Four times the second metric variation of -sqrt(g) <F,G>_g.
    trH,trT=trace(H),trace(T)
    FT=action(T,F);FH=action(H,F);TH=comp(T,H)
    return ((2*trace(TH)-trH*trT)*ip(F,G)+2*trH*ip(FT,G)+2*trT*ip(FH,G)
            -4*ip(s.add((1,action(TH,F)),(1,action(H,FT))),G))

@lru_cache(maxsize=None)
def J4(F,G,src):
    H=tensor(src)
    if not H:return ()
    ans=[]
    for i,j in combinations_with_replacement(range(11),2):
        T=tensor(B.sym(r.dual(i),r.dual(j)))
        z=quartic(dict(F),dict(G),H,T)
        if z:
            factor=1+int(i!=j);assert z%factor==0
            ans.append((B.sym(i,j),z//factor))
    return tuple(ans)

@lru_cache(maxsize=None)
def marked(F,src):
    if src>0:return ()
    # 24 chi delta_HT(F) = -gamma(2 H.F-tr(H) F), chi fixed in flat coordinates.
    spin=ct.gamma(fluxvar(dict(F),tensor(src)),bm.ep)
    return tuple((k,-c) for k,c in spin.items())

@lru_cache(maxsize=None)
def metric_slash(i,src):
    return tuple((k,c) for a,b,x in tensor(src) if r.dual(b)==i for k,c in r.blade((a,),31))

def expanded_trace(F,src,xi):
    H=tensor(src); F={k:Q(c) for k,c in F}
    var=s.superflux(action(H,F),xi)
    row=s.superflux(F,xi)
    # 2 delta in the symmetric frame = H applied to its output coordinate minus T(H.F).
    delta=defaultdict(Q)
    for a,b,c in H:
        for k,z in row.items():
            v,m=divmod(k,32)
            if v==r.dual(b):delta[32*a+m]+=c*z
    lhs=bm.pf.bp.filt.trace(s.add((1,delta),(-1,var)))
    rhs=s.add((-Q(1,12),ct.gamma(fluxvar(F,H),{xi:1})))
    assert lhs==rhs,(src,xi,lhs,rhs)

def checks():
    h,fields=raw.prepare(0,0,0); srcs=bm.pf.bp.allH
    for i in (0,6,8):
        F=fields[i][1]
        for a in srcs:
            for xi in (0,3,17,31):expanded_trace(F,a,xi)
    for a,b in ((0,2),(0,8),(6,8)):
        F,G=dict(fields[a][1]),dict(fields[b][1])
        for i in srcs:
            for j in srcs:
                H,T=tensor(i),tensor(j)
                x=quartic(F,G,H,T)
                assert x==quartic(F,G,T,H)==quartic(G,F,H,T)
    print("792 traced source columns; 13068 seagull Hessian symmetry and flux exchange checks",flush=True)
if __name__=="__main__":checks()
