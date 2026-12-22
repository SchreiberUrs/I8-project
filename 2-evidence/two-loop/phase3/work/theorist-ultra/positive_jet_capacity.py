"""Closed transverse-jet dimensions with restricted normal velocities and arity-specific monitoring."""
from simplex_reordered_allocation import *
from functools import cache
def make(mode):
    raw=load(TRACK/'A0020-gale-rank.json')['rows'];H=price('horizontal')
    tight={(n,j,m,tuple(mu),tuple(nu)):L for tag,n,j,m,mu,nu,x,D,r,L,t in H['sectors_with_negative_differentials'] if tag=='nine'}
    tr={(tuple(mu),tuple(nu)):t for mu,nu,a,b,t,I in load(TRACK/'A0020-parity.json')['trace_bounds']}
    norm=load(ROOT/'normal-jet-spherical.json');types=norm['types'];target={(q,tuple(mu),tuple(nu)):v for q,mu,nu,v in norm['rows']}
    ints={}
    if mode=="reflected":
        for q,mu,nu,c,t in load(ROOT/"normal-jet-reflections.json")["rows"]:
            key=q,tuple(mu),tuple(nu);target[key]=c
            if t is not None:ints[key]=t
    eig={}
    if mode in ('jet-twined','angular','final','reflected'):
        for v in load(ROOT/'horizontal-kernel-twining.json')['sectors']:eig[v['arity'],v['degree'],v['shift'],tuple(v['shape']),tuple(v['normal'])]=v['parity_cap']
    @cache
    def budget(n,stage):
        total=0
        for nn,j,m,mu,nu,old,rank,alt,c,t,I in raw:
            if n!=nn or not j or not alt or not I:continue
            mu=tuple(mu);nu=tuple(nu);key=n,j,m,mu,nu
            L=tight.get(key,alt);fixed=2*m==12-j and mu==tuple(8-v for v in reversed(mu))
            if not L:continue
            cap=L*((I+tr[mu,nu])//2) if fixed else L*I
            U=eig.get(key,L)
            if fixed:cap=min(cap,U*I,(L*I+max(0,2*U-L)*tr[mu,nu])//2 if U*2>=L else U*I)
            for q in range(len(nu),min(3,n-5)+1):
                active=[w for r,w,t in stage if not t and r>=4+q]
                if not active:continue
                cutoff=min(active)
                allowed=sum(v for (a,b),v in zip(types,target[q,mu,nu]) if a<cutoff)
                cap=min(cap,U*allowed)
                if fixed and (q,mu,nu) in ints:
                    trace=sum(v for (a,b),v in zip(types,ints[q,mu,nu]) if a<cutoff)
                    filled=min(L,2*U);zt=min(filled,2*U-filled)
                    cap=min(cap,(filled*allowed+zt*abs(trace))//2)
            total+=cap
        assert total<=H['dimensions']['nine']['positive'][str(n)]
        return total
    for n in range(4,10):
        if not eig:assert budget(n,())==H['dimensions']['nine']['positive'][str(n)]
    return budget
