"""A small exact unisolvent slice after normalizing the horizontal Hessian and gradient of F."""
from rank_three_profile import profiles,source_graphs,plan_function,np
from itertools import product,combinations_with_replacement
from collections import defaultdict,Counter
from functools import cache
from math import prod
def allprofiles():
    out=set(profiles());S,W=source_graphs()
    for q,w in zip(S,W):
        if not w:continue
        a,ra,*_=plan_function()(tuple(q[:4]));b,rb,*_=plan_function()(tuple(v-3 for v in q[4:]))
        for r,s in ((ra,rb),(rb,ra)):
            for y in range(1,r+1):out.add((tuple(sorted([t+1 for t in a+b]+[s+1,r-y+1])),y+1))
    return out
def vars(d,tag):return [(tag,i,j,d-i-j) for i in range(d+1) for j in range(d-i+1)]
@cache
def blocks():
    g=defaultdict(set)
    for P,q in allprofiles():
        terms=[combinations_with_replacement(vars(d,0),k) for d,k in sorted(Counter(d for d in P if d>=3).items())]
        terms.append([(x,) for x in vars(q,1)])
        for c in product(*terms):
            word=tuple(sorted(v for z in c for v in z))
            if sum(v[1]-v[2] for v in word)==0:g[tuple(sorted(set(word)))].add(word)
    return sorted(g.items(),key=lambda z:(len(z[0]),z[0]))
def sites():
    ps=(2,3,5,7,11,13);out=[]
    for support,words in blocks():
        roots=[prod(ps[support.index(j)] for j in w) for w in words];assert len(set(roots))==len(roots)
        out.extend(tuple((j,ps[k]**a) for k,j in enumerate(support)) for a in range(len(words)))
    return out
if __name__=='__main__':print('profiles',len(allprofiles()),'unisolvent',len(sites()),'block sizes',Counter(len(v) for s,v in blocks()))

