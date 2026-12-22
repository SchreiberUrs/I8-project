"""Retariff the fixed upper portfolio with the physical single-charge path tensors."""
from collections import Counter
from functools import cache
from time import process_time,perf_counter
import argparse,json
from pair_upper_tariff import branch_profile
from joint_upper_currents import (COST,ULTRA,Q,H,C,read,check_stop,singleton_maps,
    tariffs,choices,collapse,plus,table)
from five_three_pencil_price import RHO,dot

def root_function(center):
    hs=[tuple(map(Q,row)) for row in center['centered_frequencies']]
    @cache
    def root(labels):
        v=[sum(hs[k//2][d] for k in labels) for d in range(4)]
        return -dot(RHO[0],v)/dot(RHO[1],v)
    return root

def profile(tags,root,overrides):
    @cache
    def get(w,s):
        if not w:return {} if s==C else None
        if (w,s) in overrides:return overrides[w,s]
        if not(tags[w]&s):return None
        poss=[]
        for i,k in enumerate(w):
            if i and w[i-1]==k:continue
            u=w[:i]+w[i+1:]
            for q in ((C,) if s==H else (C,H)):
                p=get(u,q)
                if p is not None:poss.append(p)
            if s==H and len(w)>=3:
                for b in range(i+1,len(w)):
                    p=get(w[:i]+w[i+1:b]+w[b+1:],H)
                    if p is not None:poss.append(p)
        if not poss:return None
        out={}
        for p in poss:
            for x,n in p.items():out[x]=max(out.get(x,0),n)
        r=root(w);out[r]=1+out.get(r,0)
        return out
    return get

def load_tables(use_valuations):
    centers=read(ULTRA/'rank-three-axis-centers.json')['centers']
    solo=singleton_maps(centers,read(ULTRA/'rank-three-angular-rule.json')['hard_pairs'])
    refs={}
    for k,v in read(COST/'pair-upper-support.json')['pair_tags'].items():
        ic,j,ax,leg,*w=map(int,k.split(','))
        refs.setdefault((ic,j,ax,leg),{})[tuple(w)]=v
    old={};new={};counts=Counter()
    for k,v in solo.items():
        ic,j,ax,leg=k; root=root_function(centers[ic])
        name=f'higher-upper-{ic}-{j}-{ax}-{leg}-d4.json'
        data={tuple(map(int,w.split(','))):s for w,s in read(COST/name)['words'].items()}
        assert all(s==(v[w[0]] if len(w)==1 else refs[k][w]) for w,s in data.items() if len(w)<=2)
        coarse={w:(s if len(w)<=2 else H|C) for w,s in data.items()}
        override={}
        if use_valuations:
            name=f'valued-upper-{ic}-{j}-{ax}-{leg}.json'
            for w,fields in read(COST/name)['profiles'].items():
                w=tuple(map(int,w.split(',')))
                for s,p in zip((H,C),fields):
                    o=None if p is None else {Q(x):n for x,n in p.items()}
                    assert (o is not None)==bool(data[w]&s)
                    override[w,s]=o
        g=old[k]=profile(coarse,root,{})
        t=new[k]=profile(data,root,override)
        for w in data:
            for s in (H,C):
                a=g(w,s);b=t(w,s)
                assert b is None or a is not None and all(v<=a.get(u,0) for u,v in b.items())
                counts[len(w),s,a is not None,b is not None]+=1
    return centers,old,new,counts

def main():
    p=argparse.ArgumentParser();p.add_argument('--valued',action='store_true');o=p.parse_args()
    st=perf_counter();tic=process_time();centers,old,new,counts=load_tables(o.valued)
    idx={tuple(c['color_pair']):i for i,c in enumerate(centers)}
    rows=read(ULTRA/'five-three-ordinary-exact.json')['support']
    get=tariffs();save=Counter();raw=Counter();freq=Counter();gross=Counter()
    def flat(x):return tuple(i for i,n in enumerate(x) for _ in range(n))
    def nodes(p,q,K):
        if p is None or q is None:return 0
        u=plus(p,q);return sum(u.values())+(1 if all(v==1 for v in u.values()) else 2*K)
    for ix,(pair,words) in enumerate(rows):
        if ix%8==0:check_stop()
        ic=idx[tuple(pair)];row=table(words)
        for x in choices(row,4):
            rest=tuple(i-j for i,j in zip(row,x));xx=flat(x);a=len(xx)
            for y in choices(rest,2):
                yy=flat(y);b=len(yy);m=tuple(sorted((i-j for i,j in zip(rest,y) if i>j),reverse=True))
                for s,t,fee,eli in get(a,b,m):
                    K=min(10,8-a-b+(2 if s==H else 1)+(2 if t==H else 1)+1)
                    for j in range(2):
                        for ax in range(2):
                            kl=(ic,j,ax,0);kr=(ic,j,ax,1)
                            n0=nodes(old[kl](xx,s),old[kr](yy,t),K)
                            if not n0:continue
                            n1=nodes(new[kl](xx,s),new[kr](yy,t),K)
                            assert 0<=n1<=n0
                            gross['old']+=n0*fee;gross['new']+=n1*fee
                            if n1==n0:continue
                            why='whole tensor' if n1==0 else 'pole envelope'
                            save[why]+=(n0-n1)*eli
                            raw[why]+=(n0-n1)*fee
                            freq[why]+=1
    before=read(COST/'pair-upper-prices.json')['with_arity_cap']
    after=before-sum(save.values())
    assert abs(gross['old']-gross['new']-sum(raw.values()))<1e-10*before
    result=dict(prior=before,after=after,saved=save,gross_saved=raw,
       shared_retained=sum(raw.values())-sum(save.values()),affected_terms=freq,
       distinct_word_species={str(k):v for k,v in counts.items()},elapsed_s=perf_counter()-st,cpu_s=process_time()-tic)
    name='valued' if o.valued else 'higher'
    check_stop();(COST/f'{name}-upper-price.json').write_text(json.dumps(result,indent=2)+'\n',encoding='ascii')
    print(before,after,save,freq,result['shared_retained'],result['cpu_s'],flush=True)
if __name__=='__main__':main()
