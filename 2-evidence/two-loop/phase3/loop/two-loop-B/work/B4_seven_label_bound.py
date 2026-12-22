"""S7 invariants on the rank-two longitudinal Grassmannian."""
from collections import Counter
from functools import cache
from itertools import permutations
from math import factorial,prod
def partitions(n,limit=None):
    if n==0:yield ();return
    for k in range(min(n,limit or n),0,-1):
        yield from ((k,)+r for r in partitions(n-k,k))
def parity(p):return (-1)**sum(x>y for j,x in enumerate(p) for y in p[j+1:])
def schur_trace(shape,cycles):
    # The standard six-dimensional S7 representation drops the invariant line.
    limit=max(shape)+len(shape)
    h=[1]+[0]*limit
    for k in cycles:
        for i in range(k,limit+1):h[i]+=h[i-k]
    h=[h[i]-(h[i-1] if i else 0) for i in range(limit+1)]
    return sum(parity(p)*prod(h[row+p[i]-i] if row+p[i]>=i else 0 for i,row in enumerate(shape)) for p in permutations(range(len(shape))))
def invariant(shape,sign=0):
    vals=[];total=0
    for cs in partitions(7):
        mult=factorial(7)//prod(k**v*factorial(v) for k,v in Counter(cs).items())
        ch=schur_trace(shape,cs)
        total+=mult*ch*(-1)**(sign*(7-len(cs)))
        vals.append((cs,mult,ch))
    assert total%factorial(7)==0
    return total//factorial(7),vals
if __name__=='__main__':
    print(invariant((8,8,1,1)))
