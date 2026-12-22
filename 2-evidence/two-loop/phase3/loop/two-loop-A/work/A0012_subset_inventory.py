"""Exact rational-integrand subset DAG for the two explicitly implemented physical subfamilies.
Counts are per fixed oriented product polarization. A shared off-shell path
sum carries the Taylor coefficients of its denominator as well as its matrix.
"""
from collections import Counter
from functools import cache
from itertools import product
from math import factorial
import json
from A0012_nine_plane import hdata,add
ALL=1023
def subsets(m):
    full=m
    yield m
    while m:
        m=(m-1)&full;yield m
def build(family,ferm,h):
    f=sum(1<<i for i in ferm)
    par=lambda m:(m&f).bit_count()%2
    shifts=[tuple(sum(z[j] for i,z in enumerate(h) if m>>i&1) for j in range(5)) for m in range(1024)]
    edges=set();factors=set();nodes=set();masses=set();end=Counter();tot=0;word_count=0
    @cache
    def rec(p,m,mark):
        nodes.add((p,m,mark));masses.add((p,shifts[m]))
        spin=par(m)^(p==2 and family=='endpoint')^mark
        if m==0 and not mark:
            if spin:factors.add(('RS',p,shifts[m]))
            return 1
        n=0
        if mark and par(m)==0:
            edges.add((p,m,mark,-1));factors.add(('T',p,shifts[m]));factors.add(('RS',p,shifts[m]))
            n+=rec(p,m,False)
        for i in range(10):
            if not m>>i&1:continue
            old=m^(1<<i)
            # If the predecessor is unreachable there is no incoming edge.
            v=rec(p,old,mark)
            if not v:continue
            typ='mixed_to_spin' if i in ferm and spin else 'mixed_to_form' if i in ferm else 'Pauli_static' if spin else 'CS'
            edges.add((p,m,mark,i))
            # External Pauli spin Hessian is independent of routed momentum;
            # its following RS numerator is listed as a separate factor.
            factors.add((typ,p,() if typ=='Pauli_static' else shifts[old],i))
            if spin:factors.add(('RS',p,shifts[m]))
            n+=v
        return n
    for a in range(1024):
        if par(a):continue
        for b in (subsets(ALL^a) if family=='split' else [0]):
            if par(b):continue
            c=ALL^a^b
            assert par(c)
            if family=='split':
                n=rec(0,a,True)*rec(1,b,False)*rec(2,c,False)
            else:n=rec(0,a,False)*rec(2,c,False)
            if n:
                tot+=1;word_count+=n;end[a.bit_count()+(2 if family=='split' else 1),b.bit_count()+1,c.bit_count()+1]+=1
    if family=='endpoint':masses.add((1,shifts[0]))
    return dict(ordered_words=word_count,outer_subset_sewings=tot,reachable_path_states=len(nodes),
      distinct_path_updates=len(edges),updates_by_kind=dict(Counter('marked' if i==-1 else 'gravitino' if i in ferm else 'form' for p,m,k,i in edges)),
      distinct_scalar_propagator_routes=len(masses),raw_static_or_routed_matrices=dict(Counter(x[0] for x in factors)),
      distinct_E_path_triples=len(end),E_path_triples={','.join(map(str,k)):v for k,v in sorted(end.items())},
      memo='distinct update includes the label and predecessor, before Taylor orders, product-test rank and tensor contraction')
def main():
    h,v,_=hdata();gen=[add(a,b) for a,b in zip(h,v)]
    out={}
    for family in ('split','endpoint'):
        for geo,H in [('center',h),('generic',gen)]:
            out[family+'_'+geo]=build(family,(0,2,8),H)
    assert out['split_center']['ordered_words']==415134720//2
    # For the endpoint two paths hold all labels, with two allowed fermion distributions.
    from math import comb
    assert out['endpoint_center']['ordered_words']==2*comb(11,4)*factorial(7)*factorial(3)
    print(json.dumps(out,indent=2))
if __name__=='__main__':main()

