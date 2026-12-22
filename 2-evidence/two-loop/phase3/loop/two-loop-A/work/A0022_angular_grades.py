"""Resolve the closed eight-plane angular jet capacities into individual native normal-spin grades."""
from inspect import getsource
from collections import Counter
from time import perf_counter
from math import lcm
import json
import A0020_angular_factors as old
import numpy as np
from A0012_physical_spin11 import primes
from A0020_spin_factors import dims,conjugate
from A0019_primitive_price import load
from A0013_angular_transfer import controls
levels=(2,4,6,8,10)
source=getsource(old.calc)
source=source[:source.index('    axial=')]+"""    out=[]
    for ell in levels:
        q=2*ell
        different=rz[q*z%M]+rz[-q*z%M]-rz[(q+2)*z%M]-rz[-(q+2)*z%M]
        axial=((1+(z!=0).astype(int))*different*pow(2,-1,p))%p
        @cache
        def inside(mu):
            v=fc(mu).reshape(b,num)
            return (v[:,:-1]@axial%p)*wt%p
        out.append([int(np.sum(inside(mu)*vc(nu)%p))%p*pow(order*M,-1,p)%p for mu,nu in keys])
    return np.array(out,dtype=np.int64)
"""
ctx=dict(old.__dict__,levels=levels);exec(compile(source,__file__,'exec'),ctx)
def main():
    st=perf_counter();controls();ref=load('A0020-angular-factors')['rows']
    keys=[(tuple(mu),tuple(nu)) for mu,nu,c,x,inv in ref]
    bound=max(dims(conjugate(mu),8)*dims(nu,4) for mu,nu in keys);result=[];logs=[]
    for flip in (False,True):
        N,M=29,47;R=np.zeros((len(levels),len(keys)),object);mod=1;used=[]
        for p in primes(lcm(N,M)):
            v=ctx['calc'](keys,N,M,p,flip);R+=mod*((v.astype(object)-R)*pow(mod,-1,p)%p);mod*=p;used.append(p)
            if mod>2*bound:break
        for ix,x in np.ndenumerate(R):
            if x*2>mod:R[ix]-=mod
        assert max(map(abs,R.flat))<=bound
        N2,M2=31,53;pp=next(primes(lcm(N2,M2)));assert np.array_equal(R%pp,ctx['calc'](keys,N2,M2,pp,flip))
        assert all(sum(R[:,i])==v[3 if flip else 2] for i,v in enumerate(ref))
        result.append(R);logs.append([used,pp])
    x,y=result;assert all(x0>=abs(y0) and not (x0+y0)%2 for x0,y0 in zip(x.flat,y.flat))
    factors={k:list(map(int,(x[:,i]+y[:,i])//2)) for i,k in enumerate(keys)};raw=load('A0020-angular-gale-rank')['rows']
    new={(n,j,m,tuple(mu),tuple(nu)):L for tag,n,j,m,mu,nu,x,D,r,L,t in load('A0022-horizontal')['sectors_with_negative_differentials'] if tag=='angular'}
    pieces=Counter()
    for n,j,m,mu,nu,x,L,alt,c,t,I in raw:
        mu=tuple(mu);nu=tuple(nu);cap=new.get((n,j,m,mu,nu),alt);counts=factors[mu,nu]
        assert sum(counts)==I
        for ell,cnt in zip(levels,counts):pieces[n,len(nu),ell]+=cnt*cap
    previous=load('A0022-support')['angular_rank_caps']
    assert [sum(v for (n,l,ell),v in pieces.items() if l>r) for r in range(4)]==previous
    print(json.dumps(dict(rows=[[n,l,ell,v] for (n,l,ell),v in sorted(pieces.items()) if v],spin_grades=levels,
        normal_only={ell:sum(v for (n,l,s),v in pieces.items() if s==ell) for ell in levels},
        above_four_by_grade={ell:sum(v for (n,l,s),v in pieces.items() if l and s==ell) for ell in levels},
        independent_total_rank_tails=previous,CRT_bound=str(bound),grids=[[29,47],[31,53]],primes=logs,seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()

