"""Optimistic sensitivity of the chosen route to exact family summation.
Integer observation counts and word counts are independent of timing rates.
"""
from fractions import Fraction as Q
from collections import Counter
from pathlib import Path
import json
from A0013_angular_transfer import controls
ROOT=Path(__file__).resolve().parent
def L(s):return json.loads((ROOT/(s+'.json')).read_bytes())
def main():
    controls();prices=L('A0013-block-price');p=L('A0013-pole-price')['histogram'];base=L('A0012-price');grp=L('A0012-grouped-price')
    ans={}
    for row,m in prices['models'].items():
        if not row.endswith('given_duals'):continue
        cost=[0.]*3;words=[0]*3;places=Counter()
        for k,(method,n) in m['chosen'].items():
            fields=tuple(map(int,k.split(',')));bins=str(max(4,sum(fields)+sum(fields)%2))
            rates=base['rates_by_even_bin'][bins]+[grp['grouped_rate'][bins]]
            for j,t in enumerate(rates):
                w=n*p[k]['per_read_word_counts'][j];cost[j]+=t*w;words[j]+=w
            places[method]+=n
        assert abs(sum(cost)/m['quantum_seconds']-1)<1e-12
        ans[row]=dict(whole_other_physical_seconds=cost[0],whole_oriented_FP_seconds=cost[1],whole_grouped_bubble_seconds=cost[2],
            counts=words,placements=places)
    through8=sum(v['lower_rank_used'] for k,v in p.items() if sum(map(int,k.split(',')))<=8)
    bound=Q(2*86400*1000,through8)
    print(json.dumps(dict(routes=ans,through_eight_pole_rank_lower=through8,
        all_graphs_at_one_microsecond_ideal_1000_core_days=float(Q(through8,10**9*86400)),
        all_graphs_at_one_nanosecond_ideal_1000_core_days=float(Q(through8,10**12*86400)),
        per_pole_coordinate_budget_seconds=str(bound),per_pole_coordinate_budget_picoseconds=float(bound*10**12),
        meaning='For the complete lower-through-eight tomography specified in the least-graph-cost route. Giving all FP and grouped C bubbles for free exceeds what the named identities establish. No timing or lower bound on an unknown sparse normalized support is inferred.'),indent=2))
if __name__=='__main__':main()
