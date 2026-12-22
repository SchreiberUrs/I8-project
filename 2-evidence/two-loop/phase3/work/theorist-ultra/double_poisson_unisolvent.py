"""A torus-weight basis and block-Vandermonde nodes for the rank-one mixed Hessian slice."""
from itertools import product
from collections import defaultdict,Counter
from functools import cache
from math import prod
import sys
def degree(w):return sum(w)-2
VAR=sorted((w for w in product(range(9),repeat=4) if 1<=degree(w)<=6 and w[0]+w[2] and w[1]+w[3] and not w[2]*w[3]),key=lambda w:(degree(w),w))
WEIGHT=[(degree(w),w[2],w[3],w[0]-w[1]) for w in VAR]
@cache
def possible(i,n,c,d,h):
    if not n:return not (c or d or h)
    if i==len(VAR) or n<WEIGHT[i][0] or c<0 or d<0 or abs(h)>2*n:return False
    k,x,y,z=WEIGHT[i]
    return possible(i+1,n,c,d,h) or possible(i,n-k,c-x,d-y,h-z)
def monomials(i,n,c,d,h,prefix):
    if not n:
        if not (c or d or h):yield tuple(prefix)
        return
    for j in range(i,len(VAR)):
        k,x,y,z=WEIGHT[j]
        if k>n:break
        if possible(j,n-k,c-x,d-y,h-z):
            prefix.append(j)
            yield from monomials(j,n-k,c-x,d-y,h-z,prefix)
            prefix.pop()
@cache
def blocks():
    groups=defaultdict(list)
    for alpha in monomials(0,12,7,7,0,[]):groups[tuple(sorted(set(alpha)))].append(alpha)
    assert sum(map(len,groups.values()))==16588
    return sorted(groups.items(),key=lambda z:(len(z[0]),z[0]))
@cache
def sites():
    primes=(2,3,5,7,11,13,17,19,23,29,31,37)
    z=[]
    for s,words in blocks():
        roots=[prod(primes[s.index(j)] for j in w) for w in words];assert len(set(roots))==len(roots)
        for r in range(len(words)):z.append(tuple((j,primes[k]**r) for k,j in enumerate(s)))
    return z
if __name__=='__main__':
    a=sites()
    print('variables',len(VAR),'nodes',len(a),'supports',len(blocks()),'block sizes',Counter(len(w) for s,w in blocks()),'largest coordinate',max(v for s in a for i,v in s),'max nonzero jet variables',max(map(len,a)))

