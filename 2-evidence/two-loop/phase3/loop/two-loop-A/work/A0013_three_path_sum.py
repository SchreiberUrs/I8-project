"""Sum labelled Laplace-kernel insertions on three occupied theta paths.
A benchmark for the propagator and positive-spin tensor parts of the general
Fourier algorithm. The labelled scalar potentials are independent test sources.
"""
from collections import Counter
from itertools import combinations,permutations,product
from fractions import Fraction as Q
from functools import cache
from math import factorial as fact,comb,prod
from time import perf_counter
from pathlib import Path
import json,sys
from A0013_riesz_theta import (controls,half_gamma,rieszscale,differential,folded_three,fourier,
    integrate_poly,polarization,fmpz_mpoly_ctx)
from A0013_summed_paths import data,bitset

def make_paths(ps,cap):
    n=len(ps);k=len(ps[0]);R=fmpz_mpoly_ctx.get(tuple('x'+str(i) for i in range(k)))
    X=R.gens();one=R.constant(1);zero=R.constant(0)
    memory={0:[one]+[zero]*cap};mom={0:(0,)*k}
    def edge(base,p):
        lin=sum((2*q*x for q,x in zip(p,X)),zero);mass=sum(q*q for q in p)
        out=base.copy()
        for d in range(1,cap+1):
            out[d]-=lin*out[d-1]
            if d>=2:out[d]-=mass*out[d-2]
        return out
    for S in range(1,1<<n):
        l=S&-S;i=l.bit_length()-1;mom[S]=tuple(x+y for x,y in zip(mom[S^l],ps[i]))
        src=[zero]* (cap+1);active=S
        while active:
            l=active&-active;active^=l;prev=memory[S^l]
            for d in range(cap+1):src[d]=src[d]+prev[d]
        memory[S]=edge(src,mom[S])
    def ordered(seq):
        S=0;row=memory[0]
        for i in seq:S|=1<<i;row=edge(row,mom[S])
        return row
    return memory,ordered

def splits(n,sizes):
    for I in combinations(range(n),sizes[0]):
        S=bitset(I);left=[i for i in range(n) if not S>>i&1]
        for J in combinations(left,sizes[1]):
            T=bitset(J);yield S,T,((1<<n)-1)^S^T

def run(n,k,mode):
    verify=mode=='check';all_sizes=mode=='all'
    assert mode in ('check','sum','all')
    controls();start=perf_counter();ps=data(n,k)
    if n==4:
        sz=(1,1,2);extra=(2,3,2);ell,vec,inv=2,(1,2,-1),()
    elif n==6:
        sz=(2,2,2);extra=(1,1,1);ell,vec,inv=2,(1,2,-1),()
    elif n==8:
        sz=(2,3,3);extra=(1,1,1);ell,vec,inv=2,(1,2,-1),((1,2),)
    elif n==10:
        sz=(3,3,4);extra=(1,1,1);ell,vec,inv=2,(1,2,-1),((0,1),(1,2))
    else:raise ValueError(n)
    r0=ell//2+len(inv);cap=22+2*r0-2*(n+sum(extra));assert cap>=0
    norm=Q(4)**(11-n-sum(extra)) * (-1 if (r0-cap//2)%2 else 1) / (2*half_gamma(5))
    D,ordered=make_paths(ps,cap);shape=polarization(ell,vec,inv)
    tx=perf_counter()
    @cache
    def path(S,rho,d,m):
        acc=Counter()
        for ex,c in D[S][d].terms():
            e=tuple(map(int,ex));j=(d+sum(e))//2
            assert 2*j==d+sum(e)
            a=S.bit_count()+rho+j
            const=Q((-1)**j,4**j)*rieszscale(a)*int(c)
            for key,v in differential(a,e,m).items():acc[key]+=const*v
        return {key:v for key,v in acc.items() if v}
    total=Q();num=0;contractions=0
    def kernel(Ss,ds,rs):
        return folded_three([path(S,rho,d,m) for S,rho,d,m in zip(Ss,extra,ds,rs)])
    if verify:
        split_list=list(splits(n,sz))
    else:
        split_list=[]
    for Ss in split_list:
        if num%128==0:controls()
        num+=1
        for d0 in range(cap+1):
            for d1 in range(cap+1-d0):
                ds=(d0,d1,cap-d0-d1)
                for rs,mul in shape.items():
                    total+=mul*kernel(Ss,ds,rs);contractions+=1
    direct_fourier=total*norm
    geometric_seconds=perf_counter()-tx if verify else None
    @cache
    def entries(S,d):
        return tuple((tuple(map(int,e)),int(c)) for e,c in D[S][d].terms())
    @cache
    def master(abc,es):
        if any(sum(axes)%2 for axes in zip(*es)):return Q()
        return sum((v*fourier(abc,es,rs) for rs,v in shape.items()),Q())
    # Sum identical terminal monomials across every ordered label assignment
    # before performing even the universal angular contraction.
    merged=Counter();num=0;scalar_joins=0
    size_list=[sz] if not all_sizes else [(i,j,n-i-j) for i in range(1,n-1) for j in range(1,n-i)]
    t1=perf_counter()
    for sizes in size_list:
        for Ss in splits(n,sizes):
            if num%512==0:controls()
            num+=1
            for d0 in range(cap+1):
                for d1 in range(cap+1-d0):
                    ds=(d0,d1,cap-d0-d1)
                    for terms in product(*(entries(S,d) for S,d in zip(Ss,ds))):
                        es=tuple(e for e,_ in terms)
                        if any(sum(x)%2 for x in zip(*es)):continue
                        abc=tuple(s+b+(d+sum(e))//2 for s,b,d,e in zip(sizes,extra,ds,es))
                        merged[abc,es]+=prod(z for _,z in terms);scalar_joins+=1
    total=sum((w*master(abc,es) for (abc,es),w in merged.items() if w),Q())
    assert total and (not verify or total==direct_fourier)
    t2=perf_counter();test={}
    if verify:
        empirical=Q();orders=0
        for Ss in splits(n,sz):
            paths=[list(permutations(i for i in range(n) if S>>i&1)) for S in Ss]
            for seqs in product(*paths):
                val=Q();jets=[ordered(seq) for seq in seqs]
                for d0 in range(cap+1):
                    for d1 in range(cap+1-d0):
                        ds=(d0,d1,cap-d0-d1)
                        for raw in product(*(p[d].terms() for p,d in zip(jets,ds))):
                            es=tuple(tuple(map(int,e)) for e,_ in raw)
                            abc=tuple(s+r+(sum(e)+d)//2 for s,r,e,d in zip(sz,extra,es,ds))
                            val+=prod(int(c) for _,c in raw)*integrate_poly(abc,es,ell,vec,inv)
                empirical+=val;orders+=1
        assert empirical==total and orders==fact(n),(empirical,total)
        test=dict(individual_order_and_projective_evaluations=orders,seconds=perf_counter()-t2)
    return dict(fields=n,tangent_rank=k,momenta=ps,sizes=sz,bare_power=extra,
        harmonic=[ell,vec,inv],Taylor_degree=cap,subsets=len(D),label_partitions=num,size_bins=size_list,ordered_graphs=len(size_list)*fact(n),
        angular_terms=len(shape),Fourier_sews=contractions,transformed_path_blocks=path.cache_info().currsize,
        pole=str(total),subset_seconds=tx-start,Fourier_seconds=t2-t1,measured_seconds=tx-start+t2-t1,independent_control=test,
        independent_pathwise_transform_seconds=geometric_seconds,scalar_joins=scalar_joins,universal_Fourier_keys=len(merged),
        scope='All labelled orderings and assignments at the displayed path sizes with scalar potential sources and a polarized tensor numerator. A proof and benchmark of the heat-kernel contraction; the physical CJS Hessian carries additional state indices and vertices.')
if __name__=='__main__':print(json.dumps(run(int(sys.argv[1]),int(sys.argv[2]),sys.argv[3]),indent=2))
