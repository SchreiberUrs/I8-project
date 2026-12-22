"""Characteristic-zero toric unit audit for all ten inner masses on
the single-collision 3210 flag. At marked t=0, fusion has determinant
one and the six-wave momenta are the original remaining six momenta."""
from A0010_collision import BASE,DELTA,XI,controls,W,check
from A0010_verify_matrix import read
from itertools import combinations
from collections import Counter
from flint import fmpq_mpoly_ctx
from math import prod
import json
P=fmpq_mpoly_ctx.get(('s1','s2','s3','eps'));a,b,c,e=P.gens()
def br(x,y):return x[0]*y[1]-x[1]*y[0]
def mass_at_mark_zero(j,inds):
    soft=[q for q in range(3,7) if q!=j]
    ss=[prod((a,b,c)[soft.index(k):]) if k in soft else 0 for k in range(3,7)]
    rr=[list(v) for v in BASE];rr[-1]=[v+e*h for v,h in zip(BASE[-1],DELTA)]
    low=[(x,1) for x in XI];hs=[tuple(int(k==0)-sum(z*d[h]*l[k] for z,d,l in zip(ss,rr,low)) for k in (0,1)) for h in (0,1)]+[(1,0)]
    ts=[(1,0),(0,1),(-1,-1)]+[tuple(t*z for t in r) for r,z in zip(rr,ss)]
    ls=hs+low
    m=sum(br(ls[i],ls[k])*br(ts[k],ts[i]) for i,k in combinations(inds,2))
    assert m
    return m
def main():
    controls();ref=read(W/'A0010-3210-GX-exchange-0.json')
    exact={};number=0;summary=Counter()
    for j in range(3,7):
        for i in range(7):
            if i==j:continue
            orig=[i]+[k for k in range(7) if k not in (i,j)]
            vs=[]
            for t in list(combinations(range(6),3))[:10]:
                A=tuple(orig[k] for k in t);m=mass_at_mark_zero(j,A)
                m2=mass_at_mark_zero(j,tuple(k for k in orig if k not in A));assert m==m2
                p=m.to_dict();d=tuple(min(v[k] for v in p) for k in range(3))
                unit0=p.get(d+(0,),0);assert unit0
                dd=(0,*map(int,d))
                assert dd in ((0,0,0,1),(0,0,1,1),(0,0,1,2))
                if dd[-1]==2:
                    assert len(set(A)&set(range(3))) in (0,3)
                    # Any t-dependent term has toric exponent >=(1,1,1,1).
                    # An all-soft triple has ordinary mass order at least 2.
                vs.append([dd,str(unit0)])
            exact[j,i]=vs
    for k,v in ref['values'].items():
        j,t,i=map(int,k.split('-'));ds=[tuple(s[1]) for s in v['parts'][0]]
        assert ds==[d for d,c0 in exact[j,i]]
        number+=len(ds);summary.update(str(z) for z in ds)
    return dict(rational_flag=BASE,distinct_labelled_mass_units=len(exact)*10,angular_mass_units=number,
                orders=dict(summary),nonunit_inner_masses=0,
                smallest_absolute_unit=min(abs(int(v)) for vals in exact.values() for _,v in vals),
                context='The sole external D,B collision has an exactly linear mass. Every inner mass monomial has a rational unit at epsilon=0.',
                units={f'{j}-{i}':vs for (j,i),vs in exact.items()})
if __name__=='__main__':print(json.dumps(main(),separators=(',',':')))

