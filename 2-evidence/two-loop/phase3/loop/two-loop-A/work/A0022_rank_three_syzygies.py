"""Alternating negative-total-degree cancellation in the exact maximal-minor resolution."""
from collections import Counter
from functools import cache
from math import factorial
from time import perf_counter
import json
from A0020_gale_terms import standardize
from A0020_fourdim import zc
from A0022_rank_three import chars,exterior
from A0013_angular_transfer import controls
from A0019_primitive_price import load
def terms(n,m,mu):
    out=[]
    for i in range(n-4):
        for j in range(i//2+1):
            v=(i-j,j);lo=6-m;hi=14-m;w=(hi-v[1],hi-v[0],*mu,lo+v[0],lo+v[1])
            e=tuple(x+n-1-h for h,x in enumerate(w))
            if len(set(e))<n:continue
            deg=sum(a<b for h,b in enumerate(e) for a in e[:h])
            if deg>i:continue
            g=tuple(x-n+1+h for h,x in enumerate(sorted(e,reverse=True)))
            assert sum(g)==4*n
            key,s=standardize(g);out.append((deg-i,i,key,s))
    return out
def main():
    st=perf_counter();controls();raw=load('A0022-rank-three');old=load('A0021-lowrank')
    keys=set();cases={}
    for n,m,mu,*_ in raw['rows']:
        c=terms(n,m,tuple(mu)) if n>=5 else [];cases[n,m,tuple(mu)]=c;keys.update(k for _,__,k,s in c)
    atlas,num=chars(keys)
    @cache
    def cross(k,s,i):
        n=k[0];t=0
        for cy,v in atlas[k].items():
            c=tuple(map(int,cy));t+=factorial(n)//zc(c)*v*(-1)**(s*(n-len(c)))*exterior(c,4+i)
        assert t>=0 and t%factorial(n)==0
        return t//factorial(n)
    rows=[];total=Counter();kernel=Counter()
    for n,m,mu,L,I,S,diag,oldD,orr,prev in raw['rows']:
        e=Counter()
        for j,i,k,s in cases[n,m,tuple(mu)]:e[j]+=cross(k,s,i)
        assert e[0]==diag
        r=0;negative=[]
        for j in range(min(e.keys(),default=0),0):
            r=e[j]-r;assert r>=0;negative.append([j,e[j],r])
        D=min(L,e[0]-r);assert 0<=D<=oldD
        val=min(orr,D*I+(L-D)*S);assert val<=prev
        # Pure four-plane vanishing here, before imposing an angular singlet.
        ker=min(orr,D*I);kernel[n]+=ker
        rows.append([n,m,mu,L,I,S,e[0],negative,r,D,orr,ker,val]);total[n]+=val
    tails={int(n):min(v['original'],total[int(n)]+v['positive_jets']) for n,v in old['by_arity'].items()}
    pure={int(n):min(v['original'],kernel[int(n)]+v['positive_jets']) for n,v in old['by_arity'].items()}
    print(json.dumps(dict(rows=rows,extra_shapes=num,total_shapes=len(keys),pure_rank_three_vanishing=pure,
        rank_three_angular_vanishing=tails,upper_above_three=1+sum(tails.values()),at_three=old['total']-1-sum(tails.values()),
        previous_bound=raw['rank_above_three_bound'],seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()

