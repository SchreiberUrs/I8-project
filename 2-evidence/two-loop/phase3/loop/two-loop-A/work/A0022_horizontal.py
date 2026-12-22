"""Exact negative-degree cancellations for the crossed Schur resolutions of all positive normal jets."""
from functools import cache
from collections import Counter
from math import factorial
from time import perf_counter
import json
from A0020_gale_terms import schur_steps,standardize
from A0020_gale_price_rank import skew
from A0020_fourdim import zc
from A0022_rank_three import chars
from A0013_angular_transfer import controls
from A0019_primitive_price import load
@cache
def terms(n,j,m,mu,nu):
    r=n-5;h=max(nu,default=0);th=tuple(h-x for x in reversed(nu+(0,)*(r-len(nu))) if x<h)
    lo=4-m+2*h;hi=16-j-m-2*h;out=[]
    for i,alp,L,R,v in schur_steps(th):
        w=(hi-R[1],hi-R[0],*mu,lo+L[0],lo+L[1]);e=tuple(a+n-1-i for i,a in enumerate(w))
        if len(set(e))!=n:continue
        d=sum(a<b for t,b in enumerate(e) for a in e[:t])
        if d>i:continue
        gamma=tuple(a-n+1+i for i,a in enumerate(sorted(e,reverse=True)));assert sum(gamma)==4*n
        key,s=standardize(gamma);out.append((d-i,key,(s+h)%2,th,alp,v))
    return out
def main():
    st=perf_counter();controls();groups=[load('A0020-gale-rank')['rows'],load('A0020-angular-gale-rank')['rows']];keys=set()
    for group in groups:
        for n,j,m,mu,nu,*_ in group:
            if j:keys.update(t[1] for t in terms(n,j,m,tuple(mu),tuple(nu)))
    atlas,num=chars(keys)
    @cache
    def cross(k,s,th,al):
        n=k[0];t=0
        for cy,v in atlas[k].items():
            c=tuple(map(int,cy));t+=factorial(n)//zc(c)*v*(-1)**(s*(n-len(c)))*skew(th,al,c)
        assert t>=0 and not t%factorial(n);return t//factorial(n)
    @cache
    def val(n,j,m,mu,nu):
        e=Counter()
        for d,k,s,th,al,v in terms(n,j,m,mu,nu):e[d]+=v*cross(k,s,th,al)
        r=0
        for d in range(min(e.keys(),default=0),0):
            r=e[d]-r;assert r>=0,(n,mu,nu,d,r)
        assert e[0]>=r;return e[0],r
    old=load('A0020-closed-caps')
    par={(tuple(mu),tuple(nu)):t for mu,nu,x,y,t,z in load('A0020-parity')['trace_bounds']}
    out={};rows=[]
    for tag,group in zip(('nine','angular'),groups):
        by=Counter();le=Counter();oldby=Counter()
        for n,j,m,mu,nu,x,L,alt,cc,tt,I in group:
            if not j:continue
            mu,nu=tuple(mu),tuple(nu);D,r=val(n,j,m,mu,nu)
            assert min(x,D)==alt,(n,j,m,mu,nu,D,x,alt)
            L2=min(x,D-r);assert L2<=alt
            t=I
            if tag=='nine' and 2*m==12-j and mu==tuple(8-a for a in reversed(mu)):t=(I+par[mu,nu])//2
            new=L2*t;oldby[n]+=alt*t;by[n]+=new;le[n,len(nu)]+=new
            if r:rows.append([tag,n,j,m,mu,nu,x,D,r,L2,t])
        for n in range(4,10):
            table=old['closed_nine' if tag=='nine' else 'compatible_angular_eight']['by_jet'][str(n)]
            assert oldby[n]==sum(table[1:])
        out[tag]=dict(positive={n:by[n] for n in range(4,10)},old={n:oldby[n] for n in range(4,10)},
            by_length={n:{q:le[n,q] for q in range(1,5)} for n in range(4,10)})
    print(json.dumps(dict(sectors_with_negative_differentials=rows,crossed_shapes=len(keys),new_shapes=num,dimensions=out,
        seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()

