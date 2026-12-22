"""Scalar Bott edges of the conserved rank-two normal Ward model."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import json

ROOT = Path(__file__).resolve().parent
RHO = (5, 3, 1)

def bott_table():
    rows = []
    for signs in product((1, -1), repeat=3):
        mu = tuple(sorted((a*b for a, b in zip(RHO, signs)), reverse=True))
        q = sum(a < 0 for a in mu) + sum(a+b < 0 for i,a in enumerate(mu) for b in mu[i+1:])
        s = (9-sum(mu))//2
        rows.append((q, 3*q-s, mu))
    return sorted(rows)

def slots(m, e, h, T):
    N = e + 3*T//2 - m
    if N < 0:
        return []
    if N == 0:
        g = T-m
        l = T-2*m
        q = h-g
        if (q == 0 and l>=0 and l%2==0) or (q==7 and l<=-8 and l%2==0):
            return [dict(T=T,N=N,q=q,free=True,twist=l)]
        return []
    entries = []
    for q,delta,mu in bott_table():
        if delta != e-m+3*h:
            continue
        p = T-m+q-h
        if not 0<=p<=min(N-1,3*m-1):
            continue
        twist = T-2*m-2*p
        lam = tuple((a-b-twist)//2 for a,b in zip(mu,RHO))
        assert sum(lam)==N and all(2*l+twist+b==a for l,a,b in zip(lam,mu,RHO))
        if min(lam)<0:
            continue
        entries.append(dict(T=T,N=N,q=q,p=p,lam=lam,hook=[N-p]+[1]*p))
    return entries

def main():
    table=bott_table()
    assert sorted(b for _,b,_ in table)==[0,2,3,4,5,6,7,9]
    # m>=1, h=0, free cohom contributes only e=(21-m)/2 (H7);
    # H0 requires T=m and O(-m), impossible. For h=1, H0 likewise
    # requires m<=1; H7 requires m>=2.
    for m in range(1,15):
        for h in (0,1):
            for e in range(m+10-3*h,m+25):
                assert not any(slots(m,e,h,T) for T in range(-40,40,2))
    seven = {str(h):[r for T in range(-18,36,2) for r in slots(4,10,h,T)] for h in (-2,-1,0,1)}
    assert [(x['T']//2,x['p'],x['lam']) for x in seven['1']]==[(k,2*k+1,(k+2,)*3) for k in range(6)]
    out = dict(positive_hook_table=table,seven_point_weight_20=seven,
               seven_order_two_side_residue_boost=6,three_flavour_top_edge_max=12,
               three_four_R4_with_all_right_poles_cleared=26,
               two_five_with_all_six_point_poles_cleared=56,
               free_h7_boost="3*(7-h)/2-m/2; exists only if T=m+h-7 even and twist<=-8")
    (ROOT/'rank-two-scalar-edge.json').write_text(json.dumps(out, indent=1))
    print(table)
    print("seven terminal rows",len(seven['1']))

if __name__ == '__main__':
    main()
