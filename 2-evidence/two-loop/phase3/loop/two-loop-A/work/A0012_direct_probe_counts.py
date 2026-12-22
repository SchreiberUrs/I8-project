"""Push the selected lower observation families and the full screened upper
through delta B on the ordinary route. A marked block is summed into its
nonlinear gauge variation before any unmarked quantum vertex is evaluated.
"""
from A0012_generic_tree_inventory import currents,partitions_by_type,full,comps,S
from collections import Counter
from itertools import product
from functools import cache
from math import comb,prod
from pathlib import Path
import json
def rtypes(a,g,rigid):
    h,c,s=(a.count(k) for k in S);n=h+c+s
    if g=='form':return ('C',) if n==0 else ()
    if g=='vector':
        if n==0 or (h==1 and n==1):return ('H',)
        if c==1 and n==1:return ('C',)
        if s==1 and c==0:return ('S',)
        return ()
    if s==1 and not c:return ('H','C')
    if not c and not s and (h or not rigid):return ('S',)
    if (c==1 and not s) or (s==2 and not c):return ('S',)
    return ()
def single(z):return tuple(k for k,i in zip(S,z) for j in range(i))
@cache
def changed(z,cap,g,rigid,leaves):
    if not any(z):return rtypes((),g,rigid)
    if leaves:return rtypes(single(z),g,rigid)
    which=set()
    for part in partitions_by_type(z,cap):
        for a in product(*(currents(t)[0] for t in part)):which.update(rtypes(a,g,rigid))
    return tuple(sorted(which))
@cache
def unaltered(z,cap,leaves):
    if not any(z) or leaves:return {z:1}
    res=Counter()
    for part,m in partitions_by_type(z,cap).items():
        for w in product(*(currents(t)[0] for t in part)):res[tuple(w.count(i) for i in S)]+=m
    return res
@cache
def read(z,cap,g,rigid,leaves=False):
    out=Counter()
    for u in product(*(range(n+1) for n in z)):
        ch=changed(u,cap,g,rigid,leaves)
        if not ch:continue
        left=tuple(a-b for a,b in zip(z,u));mult=prod(comb(a,b) for a,b in zip(z,u))
        for v,m in unaltered(left,cap,leaves).items():
            for tag in ch:
                x=list(v);x[S.index(tag)]+=1
                if 2<=sum(x)<=9 and x[2]%2==0:out[tuple(x)]+=m*mult
    return out
def encode(c):return {','.join(map(str,k)) if isinstance(k,tuple) else k:v for k,v in sorted(c.items())}
def main():
    r=Path(__file__).parent;load=lambda n:json.loads((r/('A0012-'+n+'.json')).read_bytes())
    dims=load('lower-chart-dimensions')['rows'];raw=load('upper-payload-231');A=Counter();B=Counter();trees=Counter();rows=0
    for n,h,c,s,g,m in dims:
        if not m:continue
        z=(h,c,s);cap=7 if n==9 else n
        rows+=m
        for k,v in read(z,cap,g,n==9).items():A[k]+=m*v
        for k,v in full(z,cap).items():trees[k]+=m*v
    def merged(z,g,rigid,m):
        for k,v in read(z,1,g,rigid,True).items():B[k]+=m*v
    for key,m in raw['raw_rigid_by_anchored_boson_and_arity'].items():
        bos,n=key.split(',');n=int(n);h=int(bos=='H');z=h,n-1-h,1
        merged(z,'spin',True,m)
        if n>2:merged((h,z[1]-1,1),'spin',False,m*(n-2))
    for key,m in raw['counts_by_current'].items():
        bos,k=key.split(',');k=int(k)
        if bos=='S':merged((0,8-k,1),'spin',False,m)
        else:
            h=int(bos=='H');z=h,9-k-h,0
            for g in ('vector','form'):merged(z,g,False,m)
    print(json.dumps(dict(lower_rows=rows,lower_queries=encode(A),upper_subleading_queries=encode(B),
        rooted_lower_operations=encode(trees),total_lower_queries=sum(A.values()),upper_subleading_queries_count=sum(B.values()),
        convention='all coordinate-design rows charged, including zero adjoint weights if any. Classical field currents and each primary variation at a labelled subset are summed before its B evaluation. Separate placements and different probe samples are charged separately. Diffeomorphism in a symmetric frame includes at most one spinor and arbitrary metric insertions in its spin compensator. Output support before component, derivative, gamma and exact-zero screening. Top ten-field reads are screened and costed separately.'),indent=2))
if __name__=='__main__':main()
