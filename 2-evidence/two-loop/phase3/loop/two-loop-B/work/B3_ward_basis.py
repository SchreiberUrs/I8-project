"""Basis checks for the lowest local-ghost Ward identities and the M2 Fierz tensor."""
from collections import Counter
from itertools import combinations,combinations_with_replacement
from math import comb
from fractions import Fraction as Q
import B2_charge_bridge as spin
import B3_flux_sector as fl

def cubic_flux():
    count=0
    for I in combinations(range(11),4):
        for m,n in combinations(range(11),2):
            lhs=fl.plus(*[fl.times(fl.bar_flux(a,I),fl.alt((a,m,n))) for a in range(11)])
            assert lhs==fl.scale(fl.pauli(m,n,I),-3)
            count+=1
    return count

def riemann_basis():
    axes=range(11)
    pairs=list(combinations(axes,2))
    for a,b in combinations_with_replacement(pairs,2):
        if set(a)&set(b):
            yield [(a,b,1)]
    for i,j,k,l in combinations(axes,4):
        # R_ij,kl - R_ik,jl + R_il,jk=0.
        yield [((i,j),(k,l),1),((i,k),(j,l),1)]
        yield [((i,k),(j,l),1),((i,l),(j,k),1)]

def cubic_metric():
    ncase=0
    for seed in riemann_basis():
        R=Counter()
        for a,b,w in seed:
            for l,r in {(a,b),(b,a)}:
                for i,j,sg in ((l[0],l[1],1),(l[1],l[0],-1)):
                    for k,t,sh in ((r[0],r[1],1),(r[1],r[0],-1)):
                        R[i,j,k,t]+=w*sg*sh
        ric=Counter()
        for (i,j,k,l),w in R.items():
            if i==k:ric[j,l]+=w*fl.eta(i)
        scalar=sum(fl.eta(i)*ric[i,i] for i in range(11))
        for m in range(11):
            left=fl.plus(*[fl.scale(fl.times(fl.alt((m,i,j)),fl.alt((k,l))),v) for (i,j,k,l),v in R.items()])
            right={(a,):4*fl.eta(m)*ric[m,a]-2*int(a==m)*scalar for a in range(11)}
            assert left=={k:v for k,v in right.items() if v},(seed,m,left,right)
        ncase+=1
    return ncase

SPINS=[tuple(c) for r in range(6) for c in combinations(range(5),r)]
def form(axes):
    p=Counter()
    for j,right in enumerate(SPINS):
        out,sg=spin.blade(tuple(axes),right)
        if sg:
            left=tuple(i for i in range(5) if i not in out)
            i=SPINS.index(left)
            p[tuple(sorted((i,j)))]+=sg*spin.bil(left,out)
    return {k:v for k,v in p.items() if v}

def multiply(p,q):
    r=Counter()
    for i,v in p.items():
        for j,w in q.items():
            r[tuple(sorted(i+j))]+=v*w
    return r

def fierz():
    """Coefficient identity for an arbitrary commuting spinor, in a Witt frame."""
    vec=[form((a,)) for a in range(11)]
    two={(a,b):form((spin.dual(a),spin.dual(b))) for a in range(11) for b in range(11)}
    for a in range(11):
        p=Counter()
        for b in range(11):
            p.update(multiply(vec[b],two[a,b]))
        assert not any(p.values())
    return 11*comb(32+4-1,4)

def main():
    result=dict(flux_identity=cubic_flux(),curvature_basis=cubic_metric(),M2_fierz_polarizations=fierz())
    assert result==dict(flux_identity=18150,curvature_basis=1210,M2_fierz_polarizations=11*comb(35,4))
    return result
if __name__=="__main__":
    print(main())
