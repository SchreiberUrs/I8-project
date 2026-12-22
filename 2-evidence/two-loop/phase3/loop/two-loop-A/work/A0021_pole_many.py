"""Exact simple-pole compression for complete one-charge subset currents at all upper arities."""
from collections import Counter
from functools import cache
from fractions import Fraction as Q
from math import comb,isqrt,prod
from time import perf_counter
import json
from A0021_pole_upper import pencil,weighted
from A0021_ranktwo import H,dot
from A0013_angular_transfer import controls
from A0021_pauli_volume import subs

def main():
    controls();st=perf_counter();x,_,point,nodes,ws,z0,fac=pencil(True);zs=[Q(i*i) for i,*_ in nodes]
    @cache
    def site(m):
        def f(z):return sum(dot(point(z)[2],H[i]) for i in range(8) if m>>i&1)
        a=f(0);b=f(1)-a
        return -a/b if b else None
    @cache
    def chain(m,z):
        if not m:return 0
        return int(site(m)==z)+max(chain(m^(1<<i),z) for i in range(8) if m>>i&1)
    @cache
    def check(roots):
        # Common denominators are monic. Individual classical template coefficients absorb
        # their constant leading factors. Both projectors at every pole have a rational frame.
        D=lambda z:prod(z-a for a in roots);m=len(roots);K=6
        cells=[]
        for a in roots:
            assert a not in zs+[z0] and a>0 and isqrt(a.numerator)**2==a.numerator and isqrt(a.denominator)**2==a.denominator
            hh=weighted(ws,[1/(z-a) for z in zs]);dd=prod(a-b for b in roots if b!=a)
            cells.append((a,(hh-fac/(z0-a))/dd,-hh/dd))
        for power in range(-K,m):
            lhs=weighted(ws,[z**power/D(z) for z in zs]);rhs=fac*z0**power/D(z0)+sum(u*a**power for a,u,v in cells);assert lhs==rhs
        for power in range(K+m):
            lhs=weighted(ws,[-z**power/D(z) for z in zs]);rhs=sum(v*a**power for a,u,v in cells);assert lhs==rhs
        return 2*(K+m)
    @cache
    def fit(A,B):
        roots={site(s) for m in (A,B) for s in subs(m) if s}
        if None in roots or any(a<=0 or isqrt(a.numerator)**2!=a.numerator or isqrt(a.denominator)**2!=a.denominator for a in roots):return (24,'ordinary chart pairs')
        if any(chain(A,a)+chain(B,a)>1 for a in roots):return (24,'higher pole')
        if 1+2*len(roots)>=24:return (24,'ordinary chart pairs')
        check(tuple(sorted(roots)));return (1+2*len(roots),'simple rational poles')
    rows={};tot=0
    for a in range(5):
        for b in range(3):
            if a+b==0:continue
            hist=Counter();stats=Counter()
            for A in range(256):
                if A.bit_count()!=a:continue
                for B in subs(255^A):
                    if B.bit_count()!=b:continue
                    n,why=fit(A,B);hist[n]+=1;stats[why]+=1
            num=comb(8,a)*comb(8-a,b);assert sum(hist.values())==num
            rows[f'{a},{b}']=dict(partitions=num,old=24*num,new=sum(k*v for k,v in hist.items()),by_number=dict(sorted(hist.items())),by_reason=stats)
            tot+=num
    assert rows['0,1']['new']==rows['1,0']['new']==24 and rows['1,1']['new']<rows['1,1']['old']
    print(json.dumps(dict(partitions_tested=tot,partition_price=rows,distinct_simple_root_families=check.cache_info().currsize,
        rule='A mass pole is simple in a whole charged current when it occurs at most once in any nested subset chain over both branches. All poles must be distinct from the ordinary and target sites, positive rational squares. Other currents keep the twelve regular comparisons.',
        seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()

