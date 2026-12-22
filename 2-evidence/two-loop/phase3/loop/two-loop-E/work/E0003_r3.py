"""Direct r^3 R-commutator from (2.1) and (A.6), independently of Q(T)."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
import json
from E0003_contact import AX,BASIS,PAIRS,PAIR_SIGNS,SIG,M,add,blade,coordinates,kernel,pairing,scale
from E0003_sources import s3_vector


def ct(v):
    return [PAIR_SIGNS[31-i]*v[31-i] for i in range(32)]


@lru_cache(None)
def spin_vector(inds,spin):
    # LU(inds)^T lambda, with all Lorentz indices lowered.
    # C0003 LL=s_k C G; LU = LL C. G_i^T=SIG_i G_i cancels the lowering signs.
    if len(set(inds))!=len(inds):
        return [0]*32
    s=(-1)**((len(inds)-1)//2)
    return scale(ct(blade(tuple(reversed(inds)),ct(spin))),s)


def biv(z,w):
    return [[-pairing(z,blade((a,b),w)) for b in AX] for a in AX]


def raised_one_form(bar_tensor,p):
    return { (a,b,c,d):bar_tensor[a][b]*p[c][d]
             for a,b in ((a,b) for a in AX for b in AX if bar_tensor[a][b])
             for c,d in ((c,d) for c in AX for d in AX if p[c][d])
             if len({b,c,d})==3 }


def vectorise(counts,spin):
    out=[[0]*32 for _ in AX]
    for (a,b,c,d),coeff in counts.items():
        if coeff:
            out[a]=add(out[a],scale(spin_vector((b,c,d),tuple(spin)),coeff))
    return out


def record():
    # Deliberately unconverted appendix transcription as a negative convention control.
    # The canonical replay uses E0003_engine.k2_field, whose N-currents are tangent.
    non_tangent=0
    lam,bar,mb,eta,_=coordinates(2)
    S,ids,form=s3_vector(lam,bar,mb,eta)
    basis=kernel([[pairing(bar,blade((a,),x)) for x in BASIS] for a in AX],32)
    r=[basis[i] for i in ids]
    lo=[[SIG[a]*SIG[b]*v for b,v in enumerate(row)] for a,row in enumerate(M(lam))]
    p=[biv(bar,t) for t in r]
    deta=[2*sum(lo[a][b]*t[a][b] for a in AX for b in AX) for t in p]
    h=[raised_one_form(mb,t) for t in p]
    # W(s,t) from the Dolbeault derivative of eta^-2 M^{ab}(bar gamma^{cd}r)
    # in Cederwall (A.6), with rst basis order inherited from the trace.
    lhs=[0]*32
    deriv_m=[0]*32
    for i,j,k in [(0,1,2),(1,2,0),(2,0,1)]:
        c1=raised_one_form(p[i],p[j])
        c2=raised_one_form(p[j],p[i])
        support=set(c1)|set(c2)|set(h[i])|set(h[j])
        delta={g:F(2,eta**2)*(c1.get(g,0)-c2.get(g,0))
                   -F(2,eta**3)*(deta[i]*h[j].get(g,0)-deta[j]*h[i].get(g,0))
               for g in support}
        W=vectorise(delta,lam)
        raw=vectorise(h[k],lam)
        for a,vec in enumerate(W):
            if not any(vec):
                continue
            non_tangent+=int(any(pairing(lam,blade((z,),vec)) for z in AX))
            dm=[[2*SIG[u]*SIG[v]*x for v,x in enumerate(row)] for u,row in enumerate(biv(lam,vec))]
            de=sum(dm[u][v]*mb[u][v] for u in AX for v in AX)
            draw=vectorise(h[k],vec)
            for b in AX:
                deriv_m=add(deriv_m,scale(raw[b],F(dm[a][b],eta**2)))
                if lo[a][b]:
                    co=lo[a][b]
                    lhs=add(lhs,scale(draw[b],F(co,eta**2)))
                    lhs=add(lhs,scale(raw[b],F(-2*co*de,eta**3)))
    rat=next(F(a,b) for a,b in zip(lhs,S) if b)
    assert all(a==rat*b for a,b in zip(lhs,S)) and not any(deriv_m)
    assert non_tangent and rat==F(-3,4)
    return dict(status="discarded unconverted tensor convention",non_tangent_uncontracted_columns=non_tangent,
                eta=str(eta),r_tangent_indices=ids,antisymmetric_three_form=str(form),
                eq_A6_commutator_vector={str(i):str(x) for i,x in enumerate(lhs) if x},
                direct_T_vector={str(i):str(x) for i,x in enumerate(S) if x},
                ratio_to_traced_T_symbol=str(rat),derivative_of_M_contraction="0")


if __name__=="__main__":
    print(json.dumps(record(),indent=2))
