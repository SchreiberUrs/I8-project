"""Intersect absolute and angular filtrations, parity and three-plane restriction data at each arity."""
from collections import Counter
from time import perf_counter
import json
from A0019_primitive_price import load
from A0013_angular_transfer import controls
def main():
    st=perf_counter();controls();old=load('A0020-closed-caps');r4=load('A0021-lowrank');r5=load('A0021-rankfive')
    ch=load('A0022-horizontal');new={tag:{(n,j,m,tuple(mu),tuple(nu)):L for t,n,j,m,mu,nu,x,D,r,L,u in ch['sectors_with_negative_differentials'] if t==tag} for tag in ('nine','angular')}
    orig={(n,tuple(mu)):(L,abs(z)) for n,mu,L,z,I,t,o,v in load('A0020-label-parity')['rows']}
    twist={(tuple(mu),tuple(nu)):bound for mu,nu,a,b,bound,I in load('A0020-parity')['trace_bounds']}
    sums={v:Counter() for v in ('pure','blind','all','singlet')};checks=[]
    for n,m,mu,L,I,S,_,neg,r,D,orr,_,prev in load('A0022-rank-three-syzygies')['rows']:
        mu=tuple(mu);pur=D*I;blind=pur+(L-D)*S
        if 2*m==12 and mu==tuple(8-a for a in reversed(mu)):
            ell,z=orig[n,mu];assert ell==L
            t=twist[mu,()]
            def loss(d):return (d*I+min(d,L-d+z)*t)//2
            pur=loss(D)
            ds={0,D,*[min(D,max(0,i)) for i in ((L+z)//2,(L+z+1)//2)]}
            blind=max(loss(d)+(L-d)*S for d in ds)
            assert 0<=pur<=orr or D==L
        sums['pure'][n]+=min(orr,pur);sums['blind'][n]+=min(orr,blind,prev)
        sums['all'][n]+=orr;sums['singlet'][n]+=min(orr,L*S)
        checks.append([n,m,mu,D,min(orr,pur),min(orr,blind,prev)])
    low=load('A0022-orthogonal-components');njet=ch['dimensions']['nine']['positive'];ang=ch['dimensions']['angular']['by_length']
    R={};above5=Counter()
    for n,j,m,mu,nu,L,co,cap in r5['rows']:
        ix=n,j,m,tuple(mu),tuple(nu);l=new['nine'].get(ix,L)
        if L:assert cap%L==0;above5[n]+=cap//L*l
    for n in range(4,10):
        q=str(n);pj=njet[q];raw=old['absolute_closed_caps'][q];intrinsic=low['rows'][q]['swap_bound']
        van=sums['pure'][n]+pj
        total=min(raw,sums['all'][n]+pj,van+intrinsic)
        a3=min(total,sums['blind'][n]+pj)
        a4=min(a3,sums['singlet'][n]+pj)
        a5=min(a4,sums['singlet'][n]+above5[n])
        R[n]=dict(arity=n,old_total=raw,new_total=total,zero_jet_full=sums['all'][n],
            three_plane_restriction_kernel_with_jets=van,three_plane_intrinsic=intrinsic,
            above_three=a3,above_four=a4,above_five=a5,positive_jets=pj)
    def absolute(k):return 1+sum(r[k] for r in R.values())
    def angular(q):return sum(v for nn,dd in ang.items() for length,v in dd.items() if int(length)>q)
    high=[absolute('new_total'),absolute('above_three'),min(absolute('above_four'),angular(0)),min(absolute('above_five'),angular(1)),angular(2),angular(3)]
    assert high[-1]==0 and all(a>=b for a,b in zip(high,high[1:]))
    print(json.dumps(dict(total=high[0],above_three=high[1],cumulative=high,rank_bins=[a-b for a,b in zip(high,high[1:])],
        per_arity=R,even_label_kernel=checks,angular_rank_caps=list(map(angular,range(4))),seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()

