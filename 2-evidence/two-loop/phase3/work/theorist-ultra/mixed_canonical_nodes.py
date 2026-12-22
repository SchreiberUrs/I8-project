"""Sparse weight blocks for the canonical pencil of cubic AAB derivatives on arbitrary mixed jets."""
from mixed_invariant_count import basis,profiles
from itertools import product
from functools import cache
from collections import defaultdict,Counter
from math import prod
C=((2,1,0,0),(0,0,2,1))
V=sorted((w for d in range(1,6) for w in basis(d) if d>1 or w[0]+w[2]==1),key=lambda w:(sum(w),w))
@cache
def batch(d):return [j for j,w in enumerate(V) if sum(w)==d+2]
def gen(p,k,w,start,current):
    if not p:
        if not any(w):yield tuple(current)
        return
    d=p[0]
    for j in batch(d):
        if j<start:continue
        v=V[j];g=tuple(a-b for a,b in zip(w,v))
        if min(g)<0:continue
        current.append(j)
        yield from gen(p[1:],k,g,j if len(p)>1 and p[1]==d else 0,current)
        current.pop()
@cache
def blocks():
    B=defaultdict(list)
    for profile in profiles:
        m=profile[0]
        for a in range(min(3,m)+1):
            for b in range(min(3,m-a)+1):
                w=(7-2*a,7-a,7-2*b,7-b);p=tuple(d for d,n in sorted(enumerate((m-a-b,)+profile[1:],1),reverse=True) for _ in range(n))
                for word in gen(p,0,w,0,[]):
                    s=tuple(sorted(set(word)));B[s].append(word)
    return sorted(B.items(),key=lambda t:(len(t[0]),t[0]))
if __name__=='__main__':
    b=blocks();print('free variables',len(V),'weight monomials',sum(len(v) for s,v in b),'supports',len(b),'max length',max(len(v) for s,v in b),'block sizes',Counter(len(v) for s,v in b),'max support',max(len(s) for s,v in b))

