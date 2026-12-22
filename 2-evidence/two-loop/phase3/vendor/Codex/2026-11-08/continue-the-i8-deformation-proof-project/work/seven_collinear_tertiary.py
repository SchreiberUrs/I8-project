"""Quadratic symbol of the pure-orbit tertiary descent, with CE and hook units fixed."""
from fractions import Fraction as F
from functools import cache
from itertools import combinations_with_replacement,permutations
import json
import seven_rank_one_extreme_hooks as A
M=A.M;E=A.E

@cache
def symbol(c,d):
    # Ordered derivative pair. Symmetrize the Clifford anticommutator before lifting.
    raw={}
    for a,b in M.pairs:
        u,v=[x for x in range(4) if x not in (a,b)]
        sg=M.eps((a,b,u,v))
        for m,x in E.hookce(c,a,b).items():
            for n,y in E.hookce(d,u,v).items():
                w=M.wedge(m,n)
                if w:M.add(raw,w[0],F(sg*x*y*w[1],2))
    lift={}
    for cm,x in raw.items():
        ab=tuple(i for i in range(4) if cm>>i&1)
        assert len(ab)==2
        h=M.wedge(1<<(4+M.pairs.index(ab)),cm&~15)
        if h:M.add(lift,h[0],-x*h[1]/3)
    chk=dict(raw)
    for cm,x in lift.items():
        for k,y in M.ce_d(cm).items():M.add(chk,k,x*y)
    assert not chk
    return lift

@cache
def splitter(q,j):
    # d: degree q-1 -> degree q. Keep the chosen preimage of each echelon boundary.
    piv={}
    for cm in A.census(q-1,j):
        v={k:F(x) for k,x in M.ce_d(cm).items()};u={cm:F(1)}
        for k,(r,h) in sorted(piv.items()):
            if k not in v:continue
            a=v[k]
            for t,x in r.items():M.add(v,t,-a*x)
            for t,x in h.items():M.add(u,t,-a*x)
        if v:
            k=min(v);a=v[k];piv[k]=({t:x/a for t,x in v.items()},{t:x/a for t,x in u.items()})
    return piv

@cache
def project(cm,q,j):
    v={cm:F(1)};u={}
    for k,(r,h) in sorted(splitter(q,j).items()):
        if k not in v:continue
        a=v[k]
        for t,x in r.items():M.add(v,t,-a*x)
        for t,x in h.items():M.add(u,t,a*x)
    return v,u

def main():
    rec={}
    for c,d in combinations_with_replacement(range(4),2):
        u=symbol(c,d);assert u==symbol(d,c) and u
        rec[str((c,d))]={str(k):str(x) for k,x in sorted(u.items())}
    for q,j in [(6,9),(7,12),(8,12),(9,15)]:
        for cm in A.census(q,j):
            v,h=project(cm,q,j);r=v.copy()
            for z,x in h.items():
                for k,y in M.ce_d(z).items():M.add(r,k,x*y)
            assert r=={cm:1}
    p=A.root/'seven-collinear-tertiary-symbol.json'
    p.write_text(json.dumps(dict(ordered_second_derivatives=rec,normalized_ce='d(v_ab)=a_a wedge a_b',normalized_hook='2 a_c v_ab - a_a v_bc - a_b v_ca',clifford='positive epsilon CAR'),indent=2))
    print(rec)

if __name__=='__main__':main()
