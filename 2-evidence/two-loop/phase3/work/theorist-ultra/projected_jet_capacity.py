"""Arity-filtered capacities of the projected eight-plane action with crossed chirality and rank-three restriction."""
from simplex_reordered_allocation import *
from functools import cache
def make(mode):
    raw=load(TRACK/'A0020-angular-gale-rank.json')['rows'];H=price('horizontal')
    fix={(n,j,m,tuple(mu),tuple(nu)):L for tag,n,j,m,mu,nu,x,D,r,L,t in H['sectors_with_negative_differentials'] if tag=='angular'}
    grades={(tuple(mu),tuple(nu)):v for mu,nu,v in load(ROOT/'angular-jet-factors.json')['rows']}
    jet={(v['arity'],v['degree'],v['shift'],tuple(v['shape']),tuple(v['normal'])):v['parity_cap'] for v in load(ROOT/'horizontal-kernel-twining.json')['sectors']}
    en={(n,m,tuple(mu)):(L,D) for n,m,mu,L,I,S,diag,neg,r,D,*_ in price('rank-three-syzygies')['rows']}
    ksign={(v['arity'],tuple(v['shape'])):v['parity_cap'] for v in load(ROOT/'en-kernel-twining.json')['sectors']}
    Lsign={(n,tuple(mu)):(L+abs(z))//2 for n,mu,L,z,*_ in load(TRACK/'A0020-label-parity.json')['rows']}
    signed={}
    if mode in ("final","reflected"):signed={(tuple(mu),tuple(nu)):tr for mu,nu,v,tr in load(ROOT/"angular-orientation-traces.json")["rows"]}
    @cache
    def cap(n,stage):
        total=0
        for nn,j,m,mu,nu,old,l,alt,c,t,I in raw:
            if nn!=n or not alt or not I:continue
            mu=tuple(mu);nu=tuple(nu);key=n,j,m,mu,nu
            L=fix.get(key,alt)
            if not L:continue
            U=L;D=L;V=L
            if not j:
                if (n,m,mu) in en:
                    La,D=en[n,m,mu];assert La==L
                if 2*m==12 and mu==tuple(8-u for u in reversed(mu)):
                    U=min(L,Lsign.get((n,mu),L));V=min(U,D,ksign.get((n,mu),D))
                else:V=D
            else:U=jet.get(key,L)
            costs=grades[mu,nu]
            rawcost=0;J=0;K=0;Jtrace=0;Ktrace=0
            fixed=2*m==12-j and mu==tuple(8-v for v in reversed(mu));tr=signed.get((mu,nu),[0]*5)
            for k,den in enumerate(costs):
                s=2*k+2
                if not den:continue
                if any(not t and w<=s and r>=4+len(nu) for r,w,t in stage):continue
                projected=not j and any(not t and w<=s and r>=3 for r,w,t in stage)
                rawcost+=den*(V if projected else U);K+=den;Ktrace+=tr[k]
                if not projected:J+=den;Jtrace+=tr[k]
            if fixed and (mu,nu) in signed:
                if not j and (n,mu) in Lsign:
                    from parity_kernel_capacity import resolved
                    rawcost=min(rawcost,resolved(L,2*U-L,D,V,J,Jtrace,K,Ktrace))
                else:
                    filled=min(L,2*U);zt=min(filled,2*U-filled)
                    rawcost=min(rawcost,(filled*K+zt*abs(Ktrace))//2)
            total+=rawcost
        return total
    return cap
