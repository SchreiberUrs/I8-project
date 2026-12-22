"""Bosonic current placements with eight exact neutral waves on a null five-space."""
from collections import Counter
from math import comb
from functools import cache
from itertools import product
from time import perf_counter
import json
from A0012_generic_tree_inventory import currents
from A0019_primitive_price import load,key,unaltered,controls
def allowed(t,counts):
    if sum(t)==1:return tuple(q for q,n in zip('HCS',t) if n)
    # Every interacting vertex carries two derivatives and the simple bosonic
    # propagator preserves boost grade. The neutral leaves have vertical grade +3.
    # Keep the unrestricted root types inside that safe grade screen.
    return tuple(q for q in currents(t)[0] if counts<=3+(2 if q=='H' else 3))
def tree(h,filtered=True):
    # Inputs A=charged form and B=charged metric or form, eight neutral forms.
    out=Counter();mixed=Counter();single=Counter()
    for a in range(9):
        for b in range(9-a):
            if a+1>8 or b+1>8:continue
            t1=(0,a+1,0);t2=(h,b+1-h,0)
            opts=[allowed(t,v) if filtered else currents(t)[0] for t,v in ((t1,a),(t2,b))]
            mult=comb(8,a)*comb(8-a,b)
            for x,y in product(*opts):
                z=(int(x=='H')+int(y=='H'),8-a-b+int(x=='C')+int(y=='C'),0)
                single[z]+=mult;out[z]+=mult
    for a in range(7):
        # The current containing both charges has 2+a inputs and is at most size 8.
        t=(h,2+a-h,0)
        for x in currents(t)[0]:
            z=(int(x=='H'),8-a+int(x=='C'),0);mixed[z]+=comb(8,a);out[z]+=comb(8,a)
    return out,single,mixed
def main():
    st=perf_counter();controls();U=load('A0020-neutral-recoil');units=load('A0019-primitive-price-scalar')['per_local_vertex_price'];res={}
    for h in (0,1):
        out,s,m=tree(h);u=unaltered((h,10-h,0),8,False)
        assert all(v<=u[k] for k,v in out.items())
        res[h]=dict(placements={key(k):v for k,v in sorted(out.items())},separate={key(k):v for k,v in sorted(s.items())},
            mixed={key(k):v for k,v in sorted(m.items())},all=sum(out.values()),before=sum(u.values()),
            per_read=sum(v*units[key(k)] for k,v in out.items()))
    print(json.dumps(dict(elementary=U['elementary_upper'],raw_top_per_type=U['raw_top_graph_products']//2,
        histograms=res,seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()
