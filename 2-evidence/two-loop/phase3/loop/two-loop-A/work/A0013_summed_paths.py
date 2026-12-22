"""Sum every ordering before the homogeneous UV residue, for a full lower C
self-energy with a long chain of ordinary CS background Hessians. The matrix
recursion is the inverse background Hessian with square-free external labels.
"""
from functools import cache
from itertools import combinations,permutations
from math import comb,prod,factorial
from time import perf_counter
from hashlib import sha256
from pathlib import Path
import json,sys
from A0013_bubble_transfer import eval_terms,ordered_symbol,original,controls,dtype,fmpz_mpoly_ctx

def bitset(I):return sum(1<<i for i in I)
def parity(a,b):
    return (-1)**sum((b% (1<<i)).bit_count() for i in range(8) if a&(1<<i))

def data(n,k):
    if n==4 and k==3:return [(1,0,0),(0,1,0),(0,0,1),(-1,-1,-1)]
    # A Euclidean rational rank-k chart in the complexified metric convention.
    # Positive first coordinate before the last leg prevents all nontrivial zero subset sums.
    p=[tuple(1+(i%3) if j==0 else (i**(j+1)+2*j*i+3*j)%11-5 for j in range(k)) for i in range(n-1)]
    return p+[tuple(-sum(a) for a in zip(*p))]

def summed(ps):
    n=len(ps);k=len(ps[0]);active=k+1;cap=20-n
    R=fmpz_mpoly_ctx.get(tuple('q'+str(i) for i in range(k))+('u',));X=R.gens();zero=R.constant(0);one=R.constant(1)
    sg=tuple(dtype(k))+(1,);plus=3-sg.count(1);dim=8-active
    assert 0<=plus<=dim and n%2==0
    signs=sg+(1,)*plus+(-1,)*(dim-plus)
    full=(1<<n)-1
    P={0:(0,)*k}
    denom={}
    for S in range(1,full+1):
        low=S&-S;i=low.bit_length()-1;P[S]=tuple(a+b for a,b in zip(P[S^low],ps[i]))
        v=P[S]
        denom[S]=(sum((2*eta*b*x for eta,b,x in zip(sg,v,X)),zero),sum(eta*b*b for eta,b in zip(sg,v)))
    assert not any(P[full])
    @cache
    def flow(i,mask):
        out=[]
        p=(*ps[i],0)
        for a,b in combinations(range(active),2):
            w=1<<a|1<<b
            if mask&w or not(p[a] or p[b]):continue
            new=255^(mask|w)
            s=parity(w,mask)*parity(w|mask,new)*prod(signs[h] for h in range(8) if new&(1<<h))
            q=s*(X[a]*p[b]-X[b]*p[a])
            out.append((new,a,b,s,q))
        return out
    answer=zero
    count={'subset_rows':0,'label_joins':0,'tensor_joins':0,'polynomial_terms_at_full':0}
    for j in range(min(3,dim)+1):
        if not 0<=3-j<=active or not 0<=3-dim+j<=active:continue
        fixed=bitset(range(active,active+j))
        starts=[bitset(I)|fixed for I in combinations(range(active),3-j)]
        memory={0:{(r,r):[one]+[zero]*cap for r in starts}}
        for hcount in range(1,n+1):
            layer={}
            for items in combinations(range(n),hcount):
                S=bitset(items);target={};controls() if S%251==0 else None
                for i in items:
                    prev=S^(1<<i);shift=(*P[prev],0);p=(*ps[i],0)
                    count['label_joins']+=1
                    for (mask,col),jet in memory[prev].items():
                        for row,a,b,s,q in flow(i,mask):
                            c=s*(shift[a]*p[b]-shift[b]*p[a])
                            k0=(row,col)
                            if S==full and row!=col:continue
                            dest=target.get(k0)
                            if dest is None:dest=[zero]* (cap+1);target[k0]=dest
                            count['tensor_joins']+=1
                            if S==full:
                                dest[cap]=dest[cap]+q*jet[cap]+c*jet[cap-1]
                            else:
                                for h,v in enumerate(jet):
                                    if v:
                                        dest[h]=dest[h]+q*v
                                        if c and h<cap:dest[h+1]=dest[h+1]+c*v
                A,B=denom[S]
                if S!=full and (A or B):
                    for jet in target.values():
                        for h in range(1,cap+1):
                            jet[h]=jet[h]-A*jet[h-1]
                            if h>1 and B:jet[h]=jet[h]-B*jet[h-2]
                layer[S]={key:v for key,v in target.items() if any(v)}
                count['subset_rows']+=len(layer[S])
            memory=layer
        for i in starts:
            jet=memory[full].get((i,i))
            if jet:answer+=comb(dim,j)*jet[cap]
    terms=[]
    for powers,value in answer.terms():
        *e,u=map(int,powers);assert not u%2
        terms.append((tuple(e),u//2,int(value)))
    count['polynomial_terms_at_full']=len(terms)
    return terms,count

def canon(terms):
    from collections import defaultdict
    a=defaultdict(int)
    for ex,j,c in terms:a[ex,j]+=c
    return sorted((ex,j,c) for (ex,j),c in a.items() if c)

def main(n,k,mode):
    controls();ps=data(n,k);st=perf_counter()
    poly,counts=summed(ps);a=perf_counter()
    value=eval_terms(k,poly);b=perf_counter()
    assert all(value)
    control={}
    if mode=='check':
        acc=[];ordered_values=[]
        for ix in permutations(range(n)):
            q=[ps[j] for j in ix];z=ordered_symbol(q)
            acc.extend(z)
            if n<=4:
                strict,delta,_=original(q);ordered_values.append((strict,delta))
        assert canon(acc)==canon(poly)
        if ordered_values:assert value==tuple(map(sum,zip(*ordered_values)))
        control=dict(explicit_permutations=factorial(n),separate_Schwinger_pairs=len(ordered_values),seconds=perf_counter()-b)
    elif mode!='sum':raise ValueError(mode)
    raw=json.dumps(canon(poly),separators=(',',':')).encode()
    print(json.dumps(dict(n=n,rank=k,ps=ps,ordered_words=factorial(n),
        short_species_words_per_long=6,strict=str(value[0]),pole_orientation_difference=str(value[1]),
        tensor_recurrence=counts,poly_sha256=sha256(raw).hexdigest(),recurrence_seconds=a-st,
        angular_seconds=b-a,control=control,seconds=perf_counter()-st,
        scope='one numbered long path with common transverse three-form; the full four-channel short bubble has its A12 weights; no unmeasured calibration or full anomaly conclusion.'),indent=2))
if __name__=='__main__':main(int(sys.argv[1]),int(sys.argv[2]),sys.argv[3])
