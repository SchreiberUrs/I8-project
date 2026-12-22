"""Exact sparse contraction of the C0004 T-check on the compact contour.
Uses the actual N-valued R2, all six permutations of its three index pairs,
and both tensor structures. The commutator and T are evaluated separately.
"""
from collections import defaultdict
from fractions import Fraction as F
from itertools import permutations, product
from functools import lru_cache
from math import prod
import json
from E0003_contact import AX,BASIS,PAIRS,SIG,M,add,blade,coordinates,kernel,pairing,scale
from E0003_sources import s3_vector
from E0003_r3 import biv,spin_vector

# C0004 uses the BSG spinor-index metric, opposite to the momentum Clifford metric.
ETA=tuple(-v for v in SIG)


def parity(p):
    return (-1)**sum(a>b for i,a in enumerate(p) for b in p[i+1:])


def sparse(mat):
    return [(a,b,mat[a][b]) for a in AX for b in AX if mat[a][b]]


def k2_field(lam,mb,p1,p2,eta):
    spin=tuple(lam)
    @lru_cache(None)
    def v5_sorted(q):
        return prod(ETA[i] for i in q)*pairing(lam,blade(q,lam))
    def v5(q):
        if len(set(q))<5: return 0
        return parity(q)*v5_sorted(tuple(sorted(q)))
    # Antisymmetry in r slots doubles the alternating sum over the tensor labels.
    mats=[sparse(a) for a in (mb,p1,p2)]
    l2=defaultdict(int)
    for perm in permutations(range(3)):
        for (a,b,u),(c,d,v),(e,f,w) in product(*(mats[j] for j in perm)):
            l2[a,b,c,d,e,f]+=2*parity(perm)*u*v*w
    coeff=defaultdict(F)
    for (a,b,c,d,e,f),val in l2.items():
        if not val: continue
        inds=(b,c,d,e)
        for i in AX:
            if i!=f:
                coeff[a,i,f]+=F(4,3)*val*ETA[f]*v5(inds+(i,))
        for pos,idx in enumerate(inds):
            if f!=idx: continue
            rest=inds[:pos]+inds[pos+1:]
            for i,j in PAIRS:
                # 1/4 antisymmetrization times 2 for summing both (i,j).
                coeff[a,i,j]+=F(-4,9)*val*ETA[f]*(-1)**pos*v5(rest+(i,j))
    W=[[0]*32 for _ in AX]
    for (a,i,j),value in coeff.items():
        if value:
            # spin_vector uses SIG-lowered coefficients. Undo lowering for N^ij.
            W[a]=add(W[a],scale(spin_vector((i,j),spin),F(value*SIG[i]*SIG[j],eta**3)))
    assert all(pairing(lam,blade((z,),vec))==0 for vec in W for z in AX)
    return W


def k1_numerator(mb,p,spin):
    out=[[0]*32 for _ in AX]
    spin=tuple(spin)
    for left,right,sg in [(mb,p,1),(p,mb,-1)]:
        for a,b,u in sparse(left):
            for c,d,v in sparse(right):
                if len({b,c,d})==3:
                    # Lowering 3 indices with ETA rather than SIG gives a minus.
                    out[a]=add(out[a],scale(spin_vector((b,c,d),spin),-sg*u*v))
    return out


def evaluate(t):
    lam,bar,mb,eta,_=coordinates(t)
    S,ids,form=s3_vector(lam,bar,mb,eta)
    basis=kernel([[pairing(bar,blade((a,),x)) for x in BASIS] for a in AX],32)
    ps=[biv(bar,basis[i]) for i in ids]
    lo=[[SIG[a]*SIG[b]*v for b,v in enumerate(row)] for a,row in enumerate(M(lam))]
    lhs=[0]*32
    dM=[0]*32
    for i,j,k in [(0,1,2),(1,2,0),(2,0,1)]:
        W=k2_field(lam,mb,ps[i],ps[j],eta)
        V=k1_numerator(mb,ps[k],lam)
        for a,w in enumerate(W):
            if not any(w): continue
            dm=[[2*SIG[u]*SIG[v]*x for v,x in enumerate(row)] for u,row in enumerate(biv(lam,w))]
            de=sum(dm[u][v]*mb[u][v] for u in AX for v in AX)
            vprime=k1_numerator(mb,ps[k],w)
            for b in AX:
                dM=add(dM,scale(V[b],F(dm[a][b],eta**2)))
                if lo[a][b]:
                    lhs=add(lhs,scale(vprime[b],F(lo[a][b],eta**2)))
                    lhs=add(lhs,scale(V[b],F(-2*lo[a][b]*de,eta**3)))
    assert not any(dM)
    assert any(lhs) and lhs==scale(S,-3), (lhs,S)
    return dict(t=t,eta=str(eta),slots=ids,three_form=str(form),
                contracted_R2_dR1={str(i):str(v) for i,v in enumerate(lhs) if v},
                qT_engine_unit={str(i):str(v) for i,v in enumerate(S) if v},
                ratio=str(next(F(v,w) for v,w in zip(lhs,S) if w)),
                tangent_N_terms=True,dM_R1="0")


if __name__=="__main__":
    print(json.dumps([evaluate(t) for t in (1,2,3)],indent=2))
