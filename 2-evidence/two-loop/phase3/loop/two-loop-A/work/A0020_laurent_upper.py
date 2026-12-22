"""Constant-term upper with exact mixed-current pole orders and raw vertex cost."""
from collections import Counter
from functools import cache
from itertools import combinations,product
from math import comb
from time import perf_counter
import json
from A0019_upper_pencil import ROOT,upper_rows,chart,ip,add,sc,controls
from A0020_neutral_price import tree,allowed
from A0019_primitive_price import key,load
from A0012_generic_tree_inventory import currents

def profile(G,ids,site):
    split=site['split'];a,b=site['a'],site['b']
    def K(x):return add(sc(ip(b,x,G),a),sc(-ip(a,x,G),b))
    orders={}
    for mask in range(1<<8):
        if mask.bit_count()>6:continue
        inds=[j for j in range(8) if mask>>j&1]+[8,9]
        x=add([0]*5,*(ids[j] for j in inds if j in split))
        y=add([0]*5,*(ids[j] for j in inds if j not in split))
        allv=add(x,y);q=ip(allv,allv,G)
        v=0 if q else 1 if ip(K(x),y,G) else 2
        assert q or v==1 or ip(K(K(x)),y,G)
        orders[mask]=v
    # A charged pair can merge once only. Each larger mixed root has one mixed
    # child and neutral leaves, or distinct singly charged children. Sum along
    # the worst strictly nested sequence, including every allowed propagator.
    worst={}
    for m in sorted(orders,key=int.bit_count):
        worst[m]=orders[m]+max([worst[m^(1<<i)] for i in range(8) if m>>i&1]+[0])
    return orders,worst
def main():
    st=perf_counter();ids=chart()[0];_,_,_,_,_,slopes,_=upper_rows()
    U=load('A0020-neutral-recoil');total=[Counter(),Counter()];plain=[Counter(),Counter()]
    bounds=[];counts=Counter();act=2*231*8
    for slope,site in zip(slopes,U['rows']):
        controls();ordr,worst=profile(slope[-1],ids,site)
        rec=Counter((k.bit_count(),v) for k,v in ordr.items() if v)
        bounds.append(dict(slope=slope[0],zero_masks={str(k):v for k,v in ordr.items() if v},
            max_nested=max(worst.values()),worst_order_by_neutral_count=[max(v for k,v in worst.items() if k.bit_count()==i) for i in range(7)]))
        for h in (0,1):
            _,sing,_=tree(h)
            for z,num in sing.items():total[h][z]+=num*act;plain[h][z]+=num*act
            for k,r in worst.items():
                n=k.bit_count()
                for field in currents((h,2+n-h,0))[0]:
                    z=(int(field=='H'),8-n+int(field=='C'),0)
                    # Multiply the one mixed wave by w^r, keep jets through r.
                    # Every argument now has polynomial degree <=r. Interpolate
                    # the coefficient of w^r in the homogeneous local vertex.
                    calls=1+(20+sum(z))*r
                    total[h][z]+=calls*act;plain[h][z]+=act
                    counts[h,sum(z),r]+=act
    u=load('A0019-primitive-price-scalar')['per_local_vertex_price']
    before=[sum(v*u[key(k)] for k,v in c.items()) for c in total]
    high=sum(v for t in total for k,v in t.items() if sum(k)==10)
    assert high==U['raw_top_graph_products']
    print(json.dumps(dict(raw_decavalent=high,raw_lower=sum(sum(t.values()) for t in total)-high,
        upper_raw_by_hist=[{key(k):v for k,v in sorted(t.items())} for t in total],
        placements_without_jets=[sum(t.values()) for t in plain],direct_seconds_by_outer=before,
        mixed_histogram={key(k):v for k,v in sorted(counts.items())},slopes=bounds,
        largest_mixed_order=max(v['max_nested'] for v in bounds),seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()
