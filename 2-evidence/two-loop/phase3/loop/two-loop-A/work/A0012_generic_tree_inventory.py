"""Labelled rooted classical field operations for all lower charts and their
complete field-component bases. Tensors are counted once per applicable field
derivative, before component cancellations or sharing between wave tuples.
"""
from A0012_tree_transport import root,partitions
from A0012_ordinary_species import comps
from itertools import product
from functools import cache
from collections import Counter
from math import comb,factorial,prod
from pathlib import Path
from time import perf_counter
import json
S='HCS'
@cache
def partitions_by_type(x,cap):
    word='H'*x[0]+'C'*x[1]+'S'*x[2];n=len(word)
    types=[tuple(sum(1 for i,a in enumerate(word) if a==s and mask>>i&1) for s in S) for mask in range(1<<n)]
    groups=Counter()
    for part in partitions((1<<n)-1):
        if max(k.bit_count() for k in part)<=cap:
            groups[tuple(sorted(types[k] for k in part))]+=1
    return groups
@cache
def currents(x):
    n=sum(x)
    if n==1:return tuple(s for s,i in zip(S,x) if i),Counter()
    out=set();updates=Counter()
    for parts,m in partitions_by_type(x,n-1).items():
        for incoming in product(*(currents(p)[0] for p in parts)):
            for v in S:
                name=root(incoming+(v,))
                if name:out.add(v);updates[name]+=m
    return tuple(sorted(out)),updates
@cache
def full(x,cap):
    res=Counter()
    for y in product(*(range(z+1) for z in x)):
        if not 2<=sum(y)<=cap:continue
        mult=prod(comb(a,b) for a,b in zip(x,y))
        state,src=currents(y)
        for s in state:res['inverse '+s]+=mult
        for s,i in src.items():res[s]+=i*mult
    for parts,m in partitions_by_type(x,cap).items():
        res['local placements']+=m*prod(len(currents(p)[0]) for p in parts)
    return res
def states(x,d):return factorial(sum(x))//prod(factorial(i) for i in x)*prod(a**b for a,b in zip(d,x))
def main():
    t=perf_counter();rows=json.loads((Path(__file__).parent/'A0012-detector-grid.json').read_bytes());acc=Counter();cost=Counter();summary={}
    for p in rows['profiles']:
        n=p['n'];k=p['physical'];sites=comb(p['variables']+p['degree'],p['variables'])*comb(n,k)
        for x in comps(k):
            for y in comps(n-k):
                z=tuple(a+b for a,b in zip(x,y))
                m=sites*states(x,(44,84,128))*states(y,(11,55,32))
                acc[z,n]+=m
        cost['local tuples']+=p['probes']//98
    assert sum(acc.values())==cost['local tuples']
    total=Counter()
    for (z,n),v in acc.items():
        for s,q in full(z,n).items():total[s]+=v*q
    summary['local']=dict(total);total.clear()
    rigid_sites=comb(63+264,63)
    for z in comps(9):
        if not z[2]%2:continue
        m=rigid_sites*states(z,(44,84,128));cost['rigid tuples']+=m
        for s,q in full(z,7).items():total[s]+=m*q
    assert 32*cost['rigid tuples']==rows['rigid_probes'];summary['rigid']=dict(total)
    print(json.dumps(dict(all_grid_tuples=cost,updates=summary,seconds=perf_counter()-t,
        scope='reuse a complete rooted solution across each of the 98 primary or 32 rigid ghost basis vectors; no reuse between separate tuples. Local placements are per one primary component. Each root update evaluates one field derivative tensor, including all component terms and tensor statistics.'),indent=2))
if __name__=='__main__':main()
