"""Explicit rational scalar transpose for the poles of the split normal projector."""
from fractions import Fraction as Q
from math import prod, comb
import json
from pathlib import Path
def ev(p,x):
    z=0
    for a in reversed(p):z=z*x+a
    return z
def times_linear(p,r):
    q=[0]*(len(p)+1)
    for i,c in enumerate(p):q[i]-=r*c;q[i+1]+=c
    return q
def div_mod(p,r,mod):
    # mod is monic, mod(r) nonzero. The numerator below vanishes at r.
    c=Q(ev(p,r),ev(mod,r))
    coeffs=[a-c*b for a,b in zip(p+[0]*(len(mod)-len(p)),mod)]
    quotient=[0]*(len(mod)-1);running=0
    for j in range(len(mod)-1,0,-1):
        running=coeffs[j]+r*running;quotient[j-1]=running
    assert coeffs[0]+r*running==0
    return quotient
def weights(roots,nodes,K):
    m=2*K;assert len(nodes)==m+len(roots) and len(set(nodes))==len(nodes) and not set(roots)&set(nodes)
    mod=[comb(K,i//2) if not i%2 else 0 for i in range(m+1)];a=[1]
    for x in nodes:
        a=times_linear(a,x)
        if len(a)>m:
            high=a.pop()
            a=[u-high*b for u,b in zip(a,mod)]
    for r in roots:a=div_mod(a,r,mod)
    return [Q(div_mod(a,x,mod)[0])*ev(mod,x)*prod(x-r for r in roots)/prod(x-y for y in nodes if y!=x) for x in nodes]
def test(roots,nodes,K):
    w=weights(roots,nodes,K)
    def apply(f):return sum(c*f(t) for c,t in zip(w,nodes))
    for j in range(1,K+1):
        assert apply(lambda t:Q(1,(1+t*t)**j))==1
        assert apply(lambda t:Q(t,(1+t*t)**j))==0
    for r in set(roots):
        for j in range(1,roots.count(r)+1):assert apply(lambda t:Q(1,(t-r)**j))==0
    return w
if __name__=='__main__':
    d=json.loads((Path(__file__).resolve().parent/'clebsch-principal-pencil.json').read_bytes())
    roots=[Q(*u) for u,k in d['first_propagator_poles'] for j in range(k)];K=d['pole_order_ceiling'];nodes=d['common_regular_nodes'][:2*K+len(roots)]
    w=test(roots,nodes,K)
    print('rational simultaneous pole subtraction, checked full basis at',len(nodes),'ordinary nodes; all weights nonzero',all(w),'largest denominator digits',max(len(str(x.denominator)) for x in w))

