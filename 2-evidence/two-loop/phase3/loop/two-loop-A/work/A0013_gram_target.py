"""Fixed-point Gram ideal in the classical transposed right side t_n.
The upper action momenta are sums of disjoint nonempty subsets of the ten
external labels. Independently compare the actual Gram entries at three shears.
"""
from collections import Counter
from itertools import combinations_with_replacement,combinations
from math import comb,gcd,lcm
from fractions import Fraction
from time import perf_counter
import json
from A0012_onepoint_upper import chart
from A0013_angular_transfer import controls

def partitions(n):
    if n==0:yield ();return
    bit=1<<(n-1)
    for parts in partitions(n-1):
        yield parts+(bit,)
        for i in range(len(parts)):yield parts[:i]+(parts[i]|bit,)+parts[i+1:]

def geometry():
    h,v,p=chart();den=lcm(*(Fraction(x).denominator for q in v for x in q))
    v0=tuple(int(x*den) for x in v[8])
    s=[sum(int(x)*y for x,y in zip(q,v0)) for q in h]
    b=[0]*8+[1,-1];assert not any(s[8:])
    A=[0];B=[0];mom=[(0,)*5]
    for i in range(10):
        A+= [x+s[i] for x in A]
        B+= [x+b[i] for x in B]
        mom += [tuple(x+y for x,y in zip(q,h[i])) for q in mom]
    assert A[-1]==B[-1]==0 and not any(mom[-1])
    tests=0
    for z in (-2,1,3):
        _,_,pts=chart(radius=z)
        assert all(tuple(int(q*den) for q in w[5:10])==tuple(z*k*y for y in v0) for w,k in zip(pts,b))
        for i in range(1,1024):
            mask=1023^i;j=mask
            while j:
                a=z*B[i]*sum(x*y for x,y in zip(v0,mom[j]))+z*B[j]*sum(x*y for x,y in zip(v0,mom[i]))
                assert a==z*(A[i]*B[j]+B[i]*A[j]);tests+=1;j=(j-1)&mask
    masses=[2*A[m]*B[m] for m in range(1,1023) if B[m] and 2<=m.bit_count()<=8]
    assert len(masses)==508 and all(masses)
    stats=Counter();max_nonneutral={}
    for part in partitions(10):
        cs=sum(bool(B[i]) for i in part);assert cs in (0,2)
        stats[len(part),cs]+=1
        for i in part:
            if not B[i]:assert sum(q*w for q,w in zip(mom[i],v0))==A[i]
        max_nonneutral[len(part)]=max(cs,max_nonneutral.get(len(part),0))
    return dict(denominator=den,hard_v_pairings=s,charges=b,disjoint_shear_tests=tests,masses=len(masses),
        partitions_total=sum(stats.values()),partitions={f'{n},{c}':v for (n,c),v in sorted(stats.items())})

def gram_count(n,m):
    g=n*(n+1)//2
    total=comb(g+m-1,m)
    if m>10-n:return total,0
    edges=list(combinations_with_replacement(range(n),2))
    pairs=[set(uv) for uv in combinations(range(n),2)]
    accepted=0
    for picks in combinations_with_replacement(edges,m):
        if any(all(i in c or j in c for i,j in picks) for c in pairs):accepted+=1
    return total,accepted

def main():
    controls();st=perf_counter();geo=geometry();counts={}
    for n in range(2,11):
        controls();cs=[gram_count(n,m) for m in range(11)]
        counts[n]=dict(max_gram_power=10-n,before=sum(a for a,b in cs),after=sum(b for a,b in cs),
            by_degree=cs)
    print(json.dumps(dict(geometry=geo,symbolic_counts=counts,seconds=perf_counter()-st,
        meaning='Raw distinct Gram monomials through degree ten, including diagonal variables before mass-shell/IBP relations. Counts exclude non-Gram tensor contractions. Necessary support condition on the classical t_n, not a sparsity claim about the lower weights.'),indent=2))
if __name__=='__main__':main()
