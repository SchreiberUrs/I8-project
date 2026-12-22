"""Exact S6 trace on the balanced weight space of the full six-point NMHV contact flag."""
from collections import Counter
from functools import cache
from itertools import permutations
from math import factorial,prod
from pathlib import Path
import json
root=Path(__file__).resolve().parent
part=(12,12,10,2)
def types(n,low=1):
    if not n:yield ()
    for i in range(low,n+1):
        for s in types(n-i,i):yield (i,)+s
def comp(n,k):
    if k==1:yield (n,)
    else:
        for i in range(n+1):
            for t in comp(n-i,k-1):yield (i,)+t
weights=list(comp(6,4))
def char(cycle):
    @cache
    def f(cs,cap):
        if not cs:return int(not any(cap))
        l=cs[0]
        return sum(f(cs[1:],tuple(z-l*x for x,z in zip(v,cap))) for v in weights if all(l*x<=z for x,z in zip(v,cap)))
    total=0
    for p in permutations(range(4)):
        caps=tuple(a+j-i for i,(a,j) in enumerate(zip(part,p)))
        if min(caps)<0:continue
        total+=(-1)**sum(x>y for i,x in enumerate(p) for y in p[i+1:])*f(tuple(sorted(cycle,reverse=True)),caps)
    return total
if __name__=='__main__':
    data=[]
    for x in types(6):
        size=720//prod(l**v*factorial(v) for l,v in Counter(x).items())
        data.append((x,size,char(x)))
    s=sum(n*c for _,n,c in data)
    assert s%720==0
    print(data,'S6 invariant dimension',s//720)
    (root/'four-flag-dimension.json').write_text(json.dumps(dict(partition=part,content=[6]*6,classes=data,dimension=s//720),indent=1))
