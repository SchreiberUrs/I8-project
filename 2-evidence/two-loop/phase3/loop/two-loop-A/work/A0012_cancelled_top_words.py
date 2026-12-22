"""Count the screened words removed by the complete bare C two-point
short bubble. All external fields lie on one dressed path with C endpoints.
"""
from A0012_top_boost_routes import endpoint,mapping,apply,add
from functools import cache
from itertools import product
from math import factorial
from time import perf_counter
from collections import Counter
import json
N=(1,0,0);C=(0,1,0);U=(0,0,1);Z=(0,0,0)
def count(tag,e):
    sl=2*(e-12)
    @cache
    def paths(seq,a,b):
        if not seq:
            m=endpoint(('C',a,b),Z,tag,sl,False)
            return {('C',m):1} if m else {}
        pre=paths(seq[:-1],a,b);out=Counter()
        for (s,m),v in pre.items():
            for t in 'HC':
                z=apply(m,mapping(s,t,0,seq[-1],tag,sl))
                if z:out[t,z]+=v
        return dict(out)
    raw=Counter();unweighted=0
    for a,b in product(range(10),repeat=2):
        if a==b:continue
        seq=tuple(C if i==a else U if i==b else N for i in range(10))
        ins=[(seq,factorial(8))] if e==13 else [(seq[:i]+(add(seq[i],seq[i+1]),)+seq[i+2:],
             factorial(8)//(2 if seq[i]==seq[i+1] else 1)) for i in range(9) if seq[i]<=seq[i+1]]
        for word,mul in ins:
            unweighted+=mul
            for short in ['CC','HC','CH','SS','ww']:
                v,w=short;k=endpoint(('C',v,w),Z,tag,sl,True)
                number=sum(t for (s,z),t in paths(word,v,w).items() if s=='C' and z&k)
                raw[short]+=mul*number
    assert unweighted==(factorial(10) if e==13 else factorial(10)*9//2)
    return dict(long_axis_fixed=dict(raw),physical_all_axes=3*sum(v for k,v in raw.items() if k!='ww'),
        FP_all_roles=6*raw['ww'],labelled_block_orders_per_long_axis=unweighted)
def main():
    t=perf_counter();out={f'{tag},{e}':count(tag,e) for tag,e in product('CH',(12,13))}
    print(json.dumps(dict(census=out,seconds=perf_counter()-t,
       scope='exact decrement of the current boost-screened numerator-word census for the zero completed bare C short bubble. Shapes have exactly one long background-carrying path, its end field is C at both bare vertices, and all screened external fields are bosons.'),indent=2))
if __name__=='__main__':main()
