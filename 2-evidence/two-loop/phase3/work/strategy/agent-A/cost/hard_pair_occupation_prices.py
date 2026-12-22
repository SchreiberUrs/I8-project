"""Price every physical five-to-three occupation at the 12 calibrated centers.
All 30 occupation possibilities preserve both common hard factors, recoil
charts, actual Bose multiplicities and the fixed classical comparison rows.
"""
from collections import Counter,defaultdict
from functools import cache
from itertools import product
from time import process_time
import json
from higher_upper_price import read,COST,ULTRA,H,C,Q,root_function,profile
from joint_upper_currents import tariffs,choices,table,collapse,plus,pencil,check_stop,singleton_maps

def main():
    t=process_time();centers=read(ULTRA/'rank-three-axis-centers.json')['centers']
    rule=read(ULTRA/'five-three-ordinary-exact.json')
    active={(tuple(pair),tuple(c)) for pair,c in rule['support']}
    nums=rule['pattern'];pats=[w for w in product(*(range(u+1) for u in nums)) if sum(w)==3]
    ones=singleton_maps(centers,read(ULTRA/'rank-three-angular-rule.json')['hard_pairs'])
    two=defaultdict(dict)
    for k,v in read(COST/'pair-upper-support.json')['pair_tags'].items():
        ic,j,ax,leg,*w=map(int,k.split(','));two[ic,j,ax,leg][tuple(w)]=v
    get=tariffs();rows=[]
    rdata=read(COST/'hard-pair-image-ranks.json')['branches'];freq=Counter()
    for ic,cen in enumerate(centers):
        check_stop();mass=pencil(cen);root=root_function(cen);prof={};fullword={}
        for j,ax,leg in product(range(2),repeat=3):
            key=ic,j,ax,leg
            tags=defaultdict(lambda:H|C)
            tags.update({(i,):s for i,s in ones[key].items()});tags.update(two[key])
            hi=read(COST/f'higher-upper-{ic}-{j}-{ax}-{leg}-d4.json')['words']
            tags.update({tuple(map(int,w.split(','))):s for w,s in hi.items()})
            ov={}
            for k,sp in read(COST/f'valued-upper-{ic}-{j}-{ax}-{leg}.json')['profiles'].items():
                for s,d in zip((H,C),sp):
                    ov[tuple(map(int,k.split(','))),s]=None if d is None else {Q(x):n for x,n in d.items()}
            prof[j,ax,leg]=profile(tags,root,ov)
        @cache
        def flat(a):return tuple(i for i,k in enumerate(a) for _ in range(k))
        def nn(p,K):
            return sum(p.values())+(1 if all(x==1 for x in p.values()) else 2*K)
        @cache
        def local(x,y,m):
            wx,wy=flat(x),flat(y);a,b=len(wx),len(wy)
            n0=nn(plus(mass(collapse(x)),mass(collapse(y))),10)
            nonshared=common=0.
            def lines(j,leg,w,field,ps):
                if len(w)<=2:
                    ans=rdata[f'{ic},{j},{leg}'][','.join(map(str,w))][0 if field==H else 1]
                    assert (not ans)==all(p is None for p in ps)
                    if len(ans)==2:
                        assert all((p is None)==(v==0) for p,v in zip(ps,ans))
                    return ans
                ok=[int(p is not None) for p in ps]
                return [2] if all(ok) else ok if any(ok) else []
            def meet(ps):
                xs=[p for p in ps if p is not None]
                return {k:min(v.get(k,0) for v in xs) for k in set.intersection(*(set(v) for v in xs))} if xs else None
            def join(ps,weights):
                xs=[v for v,q in zip(ps,weights) if v is not None and q]
                return {k:max(v.get(k,0) for v in xs) for k in set.union(*(set(v) for v in xs))} if xs else None
            for s,t,fee,eli in get(a,b,m):
                K=min(10,8-a-b+(2 if s==H else 1)+(2 if t==H else 1)+1)
                for j in range(2):
                    ls=[prof[j,ax,0](wx,s) for ax in range(2)]
                    rs=[prof[j,ax,1](wy,t) for ax in range(2)]
                    ns=[0 if l is None or r is None else nn(plus(l,r),K) for l,r in zip(ls,rs)]
                    if a+b==1:common+=sum(1 for k in ns if k)*n0*(fee-eli)
                    else:common+=2*n0*(fee-eli)
                    total=sum(ns)
                    if total:
                        L=lines(j,0,wx,s,ls);R=lines(j,1,wy,t,rs);nnew=total
                        if len(L)==2 or len(R)==2:
                            if len(L)==len(R)==2:
                                x,y=meet(ls),meet(rs)
                                if L[0]*R[0]+L[1]*R[1]==0:y=None
                            elif len(L)==2:x,y=meet(ls),join(rs,L)
                            else:x,y=join(ls,R),meet(rs)
                            nnew=0 if x is None or y is None else min(total,nn(plus(x,y),K))
                        assert nnew<=total
                        if total>nnew:freq[str((a,b,s,t))]+=1
                        nonshared+=nnew*eli
            return nonshared,common
        for c in pats:
            row=table(c);charges=[0.,0.];roots={}
            for x in choices(row,4):
                rest=tuple(a-b for a,b in zip(row,x));px=mass(collapse(x))
                for y in choices(rest,2):
                    m=tuple(sorted((a-b for a,b in zip(rest,y) if a>b),reverse=True))
                    g,comm=local(x,y,m);charges[0]+=g;charges[1]+=comm
                    for z,o in plus(px,mass(collapse(y))).items():roots[z]=max(roots.get(z,0),o)
            pair=tuple(cen['color_pair']);isold=(pair,c) in active
            rows.append(dict(ic=ic,pair=pair,counts=c,graph=charges[0],common=charges[1],
                    total=sum(charges),nodes=4*(20+sum(roots.values())),incumbent=isold))
        print('center',ic,'rows',len(pats),'CPU',round(process_time()-t,2),flush=True)
    before=sum(row['total'] for row in rows if row['incumbent'])
    ref=read(COST/'valued-upper-price.json')['after']
    assert before<=ref+2
    old=read(COST/'five-three-candidate-upper-prices.json')['rows']
    assert all(list(a['pair'])==b['pair'] and list(a['counts'])==b['counts'] and abs(a['common']-b['common'])<1 and a['graph']<=b['graph']+1 for a,b in zip(rows,old))
    assert sum(row['incumbent'] for row in rows)==227
    raw=read(ULTRA/'five-three-pencil-price.json')['upper_elementary_products']
    assert sum(row['nodes'] for row in rows if row['incumbent'])==raw
    check_stop();(COST/'hard-pair-candidate-upper-prices.json').write_text(json.dumps(
        dict(rows=rows,affected=freq,prior=before,replay_s=before-ref,pencil_products=raw,cpu_s=process_time()-t),separators=(',',':'))+'\n',encoding='ascii')
    print('replayed',before,'delta',before-ref,'candidates',len(rows),'cpu',process_time()-t)
if __name__=='__main__':main()
