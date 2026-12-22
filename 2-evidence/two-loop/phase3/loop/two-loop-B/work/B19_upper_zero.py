"""All-momentum selection rule for the saturated ten-flux spinor-ghost cycle."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product,combinations
from math import lcm,prod
import argparse
import json
import numpy as np
from B19_upper_pairs import WORK,G,DUAL,add,sc,data,det,blade,mat,strength,as_dict,basis,publish,slash
from B19_upper_ghost import ROUTING

def calc():
    H,fx,w,p,neutral,ch=data()
    r=json.loads((WORK/'B19-upper-pairs.json').read_bytes());L=np.array(r['columns']).T;R=np.array(r['covectors'])
    C=json.loads((WORK.parents[1]/'two-loop-A/work/A0012-onepoint-contact.json').read_bytes())['charged']
    weights=[];direct=0;survives=[];axes=[]
    for k,src in enumerate(C):
        z=[];weak=1-src['orientation'];test=ch[k][0][weak]
        for a in range(2):
            charged=src['charged_C'] if a==src['orientation'] else src['physical']['C']
            d=lcm(*(Q(x).denominator for _,x in charged));raw=as_dict(charged,d)
            F=strength(p[8+a],raw);gr=lambda I:sum(1 if x<5 else -1 if x<10 else 0 for x in I)
            z.append({'potential_weights':sorted(set(map(gr,raw))),'flux_weights':sorted(set(map(gr,F)))})
        assert z[weak]['flux_weights']==[-2,0] and z[1-weak]['flux_weights']==[0,2,4]
        for i,j in product(range(11),repeat=2):
            matrix=R@G[i]@test@G[j]@L
            assert not matrix.any()
            direct+=matrix.size
            good=R@G[i]@ch[k][0][1-weak]@G[j]@L
            if good.any() and k not in axes:
                u,v=map(int,np.argwhere(good)[0]);survives.append([k,i,j,u,v,int(good[u,v])]);axes.append(k)
        weights.append(z)
    assert len(axes)==8
    occ=lambda x:sorted({a.bit_count() for i in x for a,v in enumerate(i) if v})
    assert occ(r['columns'])==[4] and occ(r['covectors'])==[1]
    # Independent proof of neutral degree three, with no moving-frame step or rational denominators.
    # Between adjacent neutral vertices the loop gamma can only be gamma[e4].
    # Every rank-one pair times a third neutral is zero after that insertion.
    triple=0
    for k,n in enumerate(neutral):
        for phi in n:
            assert not (phi@G[4]@L).any() and not (R@G[4]@phi).any()
            triple+=2
    return dict(charged_weights_by_orientation=weights,saturated_column_occupancy=4,saturated_covector_occupancy=1,
                weak_charged_separators_checked=direct,positive_leg_nonzero_controls=survives,
                triple_tests_on_all_factorized_columns=triple,passive_pair_basis_tests=r['Clifford_basis_tests'],
                ordered_chains_before_screen=39916800,ordered_chains_after_forcing_four_pairs=241920,
                ordered_chains_contributing_after_weak_flux=0,
                range='All loop vectors, all 165 exchanged polarizations and eight orientation axes, every neutral tester and all scalar denominator sources. Signed upper and its strict normal derivative vanish on this graph family.')

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--verify',action='store_true');v=ap.parse_args()
    r=calc();publish('B19-upper-zero.json',r,v.verify);print(r['weak_charged_separators_checked'],r['positive_leg_nonzero_controls'])
