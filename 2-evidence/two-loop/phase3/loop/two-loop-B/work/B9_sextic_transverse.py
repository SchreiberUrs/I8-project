"""The entire six-wave relative first-height flag after its value on the four-plane has matched."""
from itertools import permutations, combinations, product
from pathlib import Path
from functools import cache
from collections import Counter
from fractions import Fraction as Q
from math import comb
import json, hashlib, sys
W=Path(__file__).resolve().parent
S=W.parents[2]/'work/two-loop-strategy'
sys.path.insert(0,str(S))
import weight_twelve_flags as flag
@cache
def alt_weight(n,s,q,t):
    if n==0:return int(not any(t))
    if t[-1]<0 or t[0]>n or sum(t)!=n*q:return 0
    total=0
    for C in flag.exterior_monomials(s,q):
        for k in range(1,1+min(t[i] for i in C)):
            v=list(t)
            for i in C:v[i]-=k
            total+=(-1)**(k-1)*alt_weight(n-k,s,q,tuple(sorted(v,reverse=True)))
    val,rem=divmod(total,n);assert rem==0 and val>=0
    return val
def mult(n,s,q,tau,alt):
    h=flag.transpose(tau)
    h=h+(0,)*(s-len(h))
    table=Counter()
    for w,sg in flag.shifts(s):
        v=tuple(sorted((x+y for x,y in zip(h,w)),reverse=True))
        if min(v)>=0 and max(v)<=n: table[v]+=sg
    f=alt_weight if alt else flag.symmetric_weight
    ans=sum(c*f(n,s,q,v) for v,c in table.items() if c)
    assert ans>=0
    return ans
F=[(a,b,c) for a,b in ((1,0),(-1,0),(0,1),(0,-1)) for c in (-1,1)]
@cache
def ext(h):
    if not 0<=h<=8:return Counter()
    if not h:return Counter({(0,0,0):1})
    return Counter(tuple(map(sum,zip(*w))) for w in combinations(F,h))
def conv(a,b):
    out=Counter()
    for (x,y,z),v in a.items():
        for (p,q,r),u in b.items():out[x+p,y+q,z+r]+=u*v
    return out
def sp5(a,b,highest):
    ch=conv(ext(a),ext(b));ch.subtract(conv(ext(a+1),ext(b-1)))
    assert min(ch.values())>=0
    h,k=highest
    v=0
    for i,j in ((2,1),(1,2)):
        for s,t in product((-1,1),repeat=2):
            v+=(1 if i>j else -1)*s*t*ch[h+2-i*s,k+1-j*t,0]
    assert v>=0
    return v
def census(spread,alt):
    ans=[]
    for q in range(1,spread):
        for r in flag.rectangles(6*q-2*spread,spread,2):
            t=(spread,spread)+r+(0,0)
            a,b=(4-q+x for x in r)
            if not 0<=b<=a<=8:continue
            n=mult(6,spread,q,t,alt)
            if n:ans.append(dict(q=q,tau=t,flavour=(a,b),copies=n,dimension5=sp5(a,b,(1,1)),
                                  singlet=sp5(a,b,(0,0))))
    return ans
def main():
    tab=census(7,True)
    lower=census(2,False)
    assert not lower
    total=sum(v['copies']*v['dimension5'] for v in tab)
    out=W/'B9-sextic-transverse.json'
    out.write_text(json.dumps(dict(first_height_sectors=tab,first_height_dimension_before_reflections=total,
        order_two_Bose_sectors=lower,inputs={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in
        (Path(__file__),S/'weight_twelve_flags.py',S/'TWO-LOOP-PROOFS.md',W/'B9-sextic-soft-recheck.json')}),
        separators=(',',':'))+'\n',encoding='utf-8')
    print(tab,total,hashlib.sha256(out.read_bytes()).hexdigest())
if __name__=='__main__':
    main()
