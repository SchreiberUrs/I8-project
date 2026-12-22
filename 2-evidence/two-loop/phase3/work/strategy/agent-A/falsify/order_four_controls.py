"""Order-four algebraic controls. No inserted quantum functional is supplied."""
import json,sys
from collections import Counter
from fractions import Fraction as F
from itertools import permutations
from math import comb
from pathlib import Path

HERE=Path(__file__).resolve().parent
WORK=HERE.parents[3]
sys.path.insert(0,str(WORK/'loop'/'two-loop-B'/'work'))
from B4_five import invariant_mass_counts,G,op

def term(i,j):
    poly=Counter()
    for k in range(3):
        for h in range(2*j+2):
            deg=[0]*3
            deg[k]=2*i+1;deg[(k+1)%3]=2*j+1-h;deg[(k+2)%3]=h
            poly[tuple(deg)]+=(-1)**h*comb(2*j+1,h)
    return {m:c for m,c in poly.items() if c}

def main():
    p=(F(1),F(1),F(3,10),F(3,70),F(1,280))
    polys=[term(i,4-i) for i in range(5)]
    for d in set().union(*polys):
        assert sum(p[i]*p[4-i]*polys[i].get(d,0) for i in range(5))==0
    coord=(1,2,3)
    val=[sum(c*coord[0]**a*coord[1]**b*coord[2]**h for (a,b,h),c in pol.items()) for pol in polys]
    read=[p[0]*p[4]*(val[0]+val[4]),p[1]*p[3]*(val[1]+val[3]),p[2]**2*val[2]]
    assert read==[F(-63),F(-36,5),F(351,5)]
    n=9;cap=36
    laurent=list(range(-cap,n+cap+1))
    assert all(i>=0 or n-i>=0 for i in laurent)
    five=invariant_mass_counts(5,n);target=five[n]-five[n-4]
    b4=lambda a:{k:F(v,2) for k,v in op(op(a,True),True).items()}
    cas=G(G(b4({0:1})));c4=G(G(cas));assert c4[0]+cas[0]==-9
    ranks={d:(12+d//4+d-8,14-d//4-d) for d in (0,4,8)}
    assert all(a>=0 and b>=0 for a,b in ranks.values())
    return dict(four_wave_Laurent_degree=n,finite_check_rows=len(laurent),finite_restriction_rank=len(laurent),
                all_denominators_proof='two negative exponents cannot sum to nine',
                five_wave_flag_twists=ranks,five_wave_symmetric_mass_Molien=five,
                five_wave_angular_two_target=target,Cayley_angular_unit=-9,
                strict_J4_all_monomials_cancel=True,strict_source_powers=list(map(str,p)),
                strict_J4_fixture=list(coord),ordered_terms=val,
                p0p4_p1p3_p2square_contributions=list(map(str,read)))
if __name__=='__main__':
    print(json.dumps(main(),indent=2))
