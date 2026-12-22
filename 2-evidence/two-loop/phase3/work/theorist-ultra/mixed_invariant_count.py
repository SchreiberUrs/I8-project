"""Count the independent GL(2)xGL(2) relative invariants in each complete physical jet profile."""
from itertools import product
from collections import Counter
from functools import cache
from math import comb
profiles=((7,0,0,0,1),(6,1,0,1),(6,0,2),(5,2,1),(4,4))
@cache
def basis(d):
    return [w for w in product(range(d+3),repeat=4) if sum(w)==d+2 and w[0]+w[2] and w[1]+w[3]]
@cache
def sym(d,n):
    if n==0:return {(0,0,0,0):1}
    z=[Counter() for j in range(n+1)];z[0][(0,0,0,0)]=1
    for w in basis(d):
        for k in range(1,n+1):
            for h,c in z[k-1].items():
                g=tuple(a+b for a,b in zip(h,w))
                if max(g)<=8:z[k][g]+=c
    return z[-1]
def count(profile):
    tp=Counter({(0,0,0,0):1})
    for d,n in enumerate(profile,1):
        if not n:continue
        q=Counter()
        for h,c in tp.items():
            for w,m in sym(d,n).items():
                g=tuple(a+b for a,b in zip(h,w))
                if max(g)<=8:q[g]+=c*m
        tp=q
    w=[tp[h] for h in ((7,7,7,7),(8,7,6,7),(7,8,7,6),(8,8,6,6))]
    return w,w[0]-w[1]-w[2]+w[3]
if __name__=='__main__':
    for p in profiles:print(p,count(p),flush=True)

