"""Price the independent necessary-zero four-particle test.
No full diagram family inventory is evaluated.
"""
from pathlib import Path
from fractions import Fraction as Q
from itertools import combinations
from math import comb,prod
from time import perf_counter
import json
from A0013_bubble_transfer import original,controls
from A0013_null_family import massless
ROOT=Path(__file__).resolve().parent
def get(s):return json.loads((ROOT/(s+'.json')).read_bytes())
def main():
    controls();t=perf_counter();d=get('A0013-null-family_4-all')
    ps,_,_=massless(4)
    # The two orientations give four times the minus-two coefficient on each
    # four-wave word. This method uses the original separated Schwinger rows.
    checks=[]
    for ids,pole in d['independent_word_controls']:
        strict,diff,_=original([ps[j] for j in ids]);assert diff==4*Q(pole)
        checks.append([ids,str(strict),str(diff)])
    assert sum(Q(v) for _,_,v in checks)==4*Q(d['period_minus_two'])
    for j in range(3):
        frac=Q(comb(2*j,j+1),4**j) if j else Q()
        assert frac==Q(1-int(j==0),4)
    # Any nontrivial two-current has only H. F_i wedge F_j = 0 for the
    # common decomposable C. Record every channel and the nonzero stress.
    masses=[]
    dot=lambda x,y:x[0]*y[0]+x[1]*y[1]-x[2]*y[2]
    for i,j in combinations(range(4),2):
        m=2*dot(ps[i],ps[j]);assert m
        masses.append([i,j,m])
    h=get('A0013-pole-price')['histogram'];v=get('A0012-price');g=get('A0012-grouped-price')
    r=v['rates_by_even_bin']['4']+[g['grouped_rate']['4']]
    rows={};sec=0;counts=[0,0,0]
    for name,m in [('0,4,0',2),('1,2,0',12),('2,0,0',6)]:
        w=h[name]['per_read_word_counts'];sw=[m*z for z in w];cost=sum(x*y for x,y in zip(sw,r));sec+=cost
        rows[name]=dict(placements=m,words=sw,seconds=cost)
        for j in range(3):counts[j]+=sw[j]
    print(json.dumps(dict(momenta=ps,pair_masses=masses,counts=counts,component_forecasts=rows,
        measured_A12_word_rates=r,worker_seconds=sec,CPU_days=sec/86400,
        orientation_identity_per_order=checks,complete_one_family_minus_two=d['period_minus_two'],
        complete_one_family_transfer_seconds=d['transfer_seconds'],time_to_recheck=perf_counter()-t,
        interpretation='Necessary zero on any matched primitive after ordinary stationary tree dressing and the fixed free normalization. It cannot return the normalized value one on C_O. Full measurement not launched.'),indent=2))
if __name__=='__main__':main()
