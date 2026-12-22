"""Nested residual forecast with partially certified rank-three nine-leg readings.

At first stationary arity separately on each branch, the extra kernel left
by the partial row set injects into its unrecovered horizontal Schur
projections. Multiple partial tests incur at most the sum of those deficits.
"""
from functools import cache
from itertools import combinations,groupby
from price_root_profiles import COST,read,check_stop

def partial_measure(planner,abs_factory,old_factory,profile,jets=False,angular=False,single=False,symplectic=False,horizontal=False,simplex=False):
    full=planner.load(planner.ROOT/'parity-kernel-allocation-reflected.json')
    f,_=abs_factory();_,old=old_factory('reflected')
    @cache
    def level(n,stage):
        _,a,b=old(stage,True);return min(a[n],f(n,stage)),b.get(n,0)
    jet=read(COST/'partial-jet-capacity.json') if jets else None
    bydim={(x['w'],','.join(map(str,x['shape']))):x['one_weight_by_normal_rank'] for x in jet['rows']} if jets else {}
    maxrank=max(x[2] for x in full['all_stages'] if x[1]==9) if jets else 3
    char=read(COST/'partial-shape-capacity.json')
    labels={(x['weight'],','.join(map(str,x['shape']))):x['missed_dimension'] for x in char['rows']}
    cert=read(COST/('all-menus-'+profile+'.json'))
    grades={(a['w'],a['r']):a['by_shape'] for a in cert['rows'] if 3<=a['r']<=maxrank}
    assert sum(len(x) for (w,r),x in grades.items() if r==3)==len(labels)
    # Reserve both conjugate normal weights even when one determines the other.
    multiplier=1 if single else 2
    if angular:
        assert jets
        from partial_angular_caps import AngularCaps
        if horizontal:
            assert symplectic
            from horizontal_shape_allocation import HorizontalCaps
            angular_caps=HorizontalCaps(profile,simplex)
        elif symplectic:
            from symplectic_shape_allocation import SymplecticCaps
            angular_caps=SymplecticCaps()
        else:angular_caps=AngularCaps()
    steps=list(full['all_stages'])
    for (w,rank),g in grades.items():
        for p in sorted({v[0] for v in g.values()}|({0.} if angular else set())|(angular_caps.rates[w,rank] if horizontal else set())):
            extra=multiplier*sum((bydim[w,h][rank-3] if jets else labels[w,h]) for h,(v,_) in g.items() if v>p)
            if angular:
                missing=tuple(sorted(h for h,(v,_) in g.items() if v>p))
                resolved=angular_caps.certified(w,rank,p,missing) if horizontal else angular_caps.deficits(w,rank-3,missing)
                exact=tuple((s,multiplier*n) for s,n in resolved)
                assert max(v for s,v in exact)<=extra
                if min(v for s,v in exact)<=2300000:steps.append([p,9,rank,w,-1,exact])
            elif extra<=2300000:steps.append([p,9,rank,w,-1,extra])
    steps.sort(key=lambda x:x[0]);stage={n:set() for n in range(4,10)};partial={}
    def price():
        val={n:level(n,tuple(sorted(v))) for n,v in stage.items()}
        actual={w:max([2]+[r for r,u,t in stage[9] if u==w and not t]) for w,_ in grades}
        active=[]
        for (w,rank),fee in partial.items():
            if rank!=actual[w]+1:continue
            if angular:
                stop=min([12]+[u for u,achieved in actual.items() if u>w and achieved>=rank])
                fee=dict(fee)[stop]
            active.append((rank,w,fee))
        best=list(val[9]);source=[[],[]]
        for size in range(1,len(active)+1):
            for qs in combinations(active,size):
                penalty=sum(q for _,__,q in qs)
                st=tuple(sorted(stage[9]|{(rank,w,0) for rank,w,_ in qs}))
                a,g=level(9,st)
                for j,k in enumerate((a,g)):
                    if k+penalty<best[j]:best[j]=k+penalty;source[j]=qs
        val[9]=tuple(best)
        ceiling=min(int(k>=4)+sum(v[0] if n<=k else v[1] for n,v in val.items()) for k in range(3,10))
        return ceiling,val,source
    rem,initial,_=price();cap=rem;low=0.;cells=[]
    for rate,group in groupby(steps,lambda e:e[0]):
        check_stop();hits=[]
        for p,n,r,w,t,z in group:
            if t==-1:
                if horizontal and (w,r) in partial:
                    prev=dict(partial[w,r]);z=tuple((s,min(old,prev[s])) for s,old in z)
                partial[w,r]=z
            else:stage[n].add((r,w,t))
            hits.append([n,r,w,t])
        now,values,source=price()
        assert now<=rem,(rate,now,rem)
        if now<rem:
            low+=(rem-now)*rate;cells.append(dict(tariff=rate,events=hits,spent=rem-now,residual=now,by_arity=values,
                partial_weight_deficits=sorted(partial.items()),selected_partial_subsets=source))
        rem=now
        if not rem:break
    assert rem==0
    return cap,low,initial,cells
