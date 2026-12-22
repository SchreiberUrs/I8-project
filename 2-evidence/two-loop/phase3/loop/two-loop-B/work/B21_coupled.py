"""Three even form-line marks with at least one internal graviton, and an available complete central Hessian."""
import argparse
from collections import Counter,defaultdict
from fractions import Fraction as F
import gzip
from B21_common import WORK,controls,record,sha256,json
from B21_three_form import native

ROOT=WORK/'B21-coupled'

def aggregate(sel,name,verify):
    doc=json.loads((WORK/'B21-coupled-mark-inventory.json').read_bytes())
    allow={tuple(q) for q in doc['two_even_flips'] if q[0] in sel and not(q[2]==1 and q[3]==q[4]==0)}
    totals=defaultdict(F);nonzero=Counter();dig=[];counts=[];hold=[];reverse=[];cycles=0
    for m in sel:
        controls();data=gzip.decompress((ROOT/('m%03d.txt.gz'%m)).read_bytes());dig.append([m,sha256(data).hexdigest()]);nm=0
        for line in data.splitlines():
            v=line.split();z=list(map(int,v[1:]))
            if v[0]==b'r':reverse.append(z[:5]+[str(F(z[5],z[6]))]);continue
            if v[0]==b'q':hold.append(z);continue
            mm,u,role,f,g,n,c,x,d=z;assert m==mm;cycles+=c
            value=-F(640*x,3*d);key=(role,f,g)
            if value:assert (m,u,role,f,g) in allow,(m,u,key,value)
            totals[key]+=value;nonzero[key]+=bool(value);nm+=bool(value)
        counts.append([m,nm])
    grouped=Counter((r,f,g) for m,u,r,f,g in allow)
    if len(sel)==128:assert sum(totals.values()) and sum(nonzero.values())
    res=dict(paired_masks=sel,A22_grouped_orbits=len(allow),nonzero_integrals=sum(nonzero.values()),
        grouped_nonzero_and_signed_value_by_paired_role_and_intermediate_species=[
        [*k,grouped[k],nonzero[k],str(totals[k])] for k in sorted(grouped)],
        full_action_and_theta_over_pi=str(sum(totals.values())),nonzero_by_mask=counts,
        nonempty_component_cycles=cycles,decoded_shard_sha256=dig,raw_Cartesian_holdouts=hold,integrated_reverse_route=reverse,
        definition='At least one of the two intermediate bosonic fields is a graviton. With the paired-spinor mark at either end this includes all three cases HH, HC and CH. With the paired mark in the middle it includes both mixed cases. The central two-spinor HH variation is the remaining even triple. The CC, CH and HC symbols on the paired backgrounds and the complete classical HH symbol on pure backgrounds enter with all derivative and nonderivative terms. Each intermediate graviton has the complete de Donder inverse, including -2/9 trace subtraction. Both native graph orderings agree on the reversal tests.')
    print(record(name,res,verify),len(allow),sum(nonzero.values()),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--masks',default='all');p.add_argument('--verify',action='store_true');p.add_argument('--rebuild',action='store_true')
    p.add_argument('--aggregate',action='store_true');p.add_argument('--label',default='all-coupled-three')
    a=p.parse_args();s=list(range(128)) if a.masks=='all' else sorted(set(map(int,a.masks.split(','))))
    assert min(s)>=0 and max(s)<128
    if a.aggregate:aggregate(s,a.label,a.verify)
    else:native(s,a.verify,True,a.rebuild)

