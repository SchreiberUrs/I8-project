"""Labeled direct rigid theta field-derivative keys, contracted by exponential generating functions.
The three paths are numbered; the marked path is zero and the marked end or T orientation is fixed.
Vertex families group all terms of the same ordinary interaction or nonlinear local SUSY variation.
"""
from collections import Counter,defaultdict
from functools import cache
from itertools import product
from math import comb,factorial
from time import perf_counter
import sys
import json
from A0012_tree_transport import root
MAXC,MAXS=(9,1) if '--charged' in sys.argv else (7,3)
DER=20+(1-MAXS)//2
SP='HCS'
@cache
def ordinary(inner,c,s):
    return root(tuple(inner)+('C',)*c+('S',)*s)
@cache
def variation(out,inner,c,s):
    v=inner+'C'*c+'S'*s
    h,C,S=v.count('H'),v.count('C'),v.count('S')
    if out in 'HC':
        if C==0 and S==1:return ('vielbein' if out=='H' else 'three-form')
    elif out=='S':
        if C==S==0 and h>=1:return 'spin connection'
        if C==1 and S==0:return 'flux'
        if C==0 and S==2:return 'fermion bilinear'

@cache
def paths(i,j,c,s,w):
    # w is the number of external labels in excess of one per ordinary Hessian.
    if w<0:return 0
    if c+s==0:return int(i==j and w==0)
    n=0
    for u in range(min(c,w+1)+1):
        for v in range(min(s,w+1-u)+1):
            if u+v==0:continue
            for k in SP:
                if ordinary(i+k,u,v):
                    n+=comb(c,u)*comb(s,v)*paths(k,j,c-u,s-v,w-u-v+1)
    return n
@cache
def path_list(i,j,d):
    return tuple((c,s,w,X) for c,s,w in product(range(MAXC+1),range(MAXS+1),range(d+1)) if (X:=paths(i,j,c,s,w)))
@cache
def path_product(ids,c,s,d):
    if not ids:return {(0,)*0:1} if c==s==d==0 else {}
    i,j,*rest=ids
    out=Counter()
    for a,b,e,n in path_list(i,j,d):
        if a>c or b>s:continue
        for k,v in path_product(tuple(rest),c-a,s-b,d-e).items():
            out[(a+b-e,)+k]+=comb(c,a)*comb(s,b)*n*v
    return out
def ends(inner,mark,cap):
    for c in range(cap+1):
        for s in range(cap+1-c):
            t=variation(inner[0],inner[1:],c,s) if mark else ordinary(inner,c,s)
            if t:yield c,s,t
def conv(A,B,cap):
    for a,b,af in A:
        for c,d,bf in B:
            if a+c+b+d>cap:continue
            if b+d>MAXS or a+c>MAXC:continue
            f=comb(MAXC,a)*comb(MAXC-a,c)*comb(MAXS,b)*comb(MAXS-b,d)
            yield MAXC-a-c,MAXS-b-d,cap-a-b-c-d,af,bf,f
def run(which):
    split=which=='split';limit=1+split;groups=Counter();triples=Counter()
    for L,R in product(product(SP,repeat=3),repeat=2):
        l,r=''.join(L),''.join(R)
        ends0=list(ends(l,not split,limit));ends1=list(ends(r,False,limit))
        if not ends0 or not ends1:continue
        for c,s,e,lf,rf,f in conv(ends0,ends1,limit):
            if split:
                marks=[(u,v,a,b,t) for u,v in product(SP,repeat=2) for a in range(min(e,c)+1)
                   for b in range(min(e-a,s)+1) if (t:=variation(u,v,a,b))]
            else:marks=[('','',0,0,'R2')]
            for u,v,a,b,m in marks:
                ids=(l[0],u,v,r[0],l[1],r[1],l[2],r[2]) if split else tuple(x for j in range(3) for x in (l[j],r[j]))
                factor=f*comb(c,a)*comb(s,b)
                for w in range(e-a-b+1):
                    for zz,n in path_product(ids,c-a,s-b,w).items():
                        p=(zz[0]+zz[1]+2,zz[2]+1,zz[3]+1) if split else tuple(x+1 for x in zz)
                        E=sum(p);assert E>=12 and E<=13+split
                        groups[(E,lf,rf,m)]+=n*factor
                        triples[p]+=n*factor
    return groups,triples
def moments(T):
    # n=0 isotropic top. At most 19 means survive after contractions.
    # Each mean contributes one of AB,AC,BC and each adjugate one of A,B,C.
    ret=set();by=Counter()
    for A,B,C in T:
        r=A+B+C-12
        for m in range(DER+1):
            D=11+2*(m+r)
            for i in range(m+1):
                for j in range(m+1-i):
                    k=m-i-j
                    for x in range(r+1):
                        for y in range(r+1-x):
                            a=A+i+j+x;b=B+i+k+y;c=C+j+k+r-x-y
                            assert a+b+c==D+1
                            if a>1:ret.add((D,a,b,c))
    for D,a,b,c in ret:by[D]+=1
    return dict(effective_marked_scalar_keys=len(ret),after_permuting_unmarked_paths=len({(D,a,min(b,c),max(b,c)) for D,a,b,c in ret}),by_dimension=sorted(by.items()))
def main():
    out={'external':[MAXC,MAXS],'momentum_degree':DER}
    for f in ('endpoint','split'):
        t=perf_counter();G,T=run(f);agg=Counter()
        for (e,*_),v in G.items():agg[e]+=v
        out[f]=dict(ordered_numerator_keys_by_E=sorted(agg.items()),path_triples=len(T),groups={'|'.join(map(str,k)):v for k,v in sorted(G.items())},triple_word_counts={','.join(map(str,k)):v for k,v in sorted(T.items())},scalar_envelope=moments(T),elapsed=perf_counter()-t)
    print(json.dumps(out,indent=2))
if __name__=='__main__':main()

