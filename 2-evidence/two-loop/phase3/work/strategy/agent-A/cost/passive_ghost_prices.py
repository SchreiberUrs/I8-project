"""Price only genuine surviving passive spin-ghost pairs, retaining their Bose fixed points."""
from collections import Counter,defaultdict
from functools import cache
from itertools import product
from time import process_time
from unittest.mock import patch
import argparse,json,sys
from mixed_upper_prices import Images
import new_center_tariffs as base
from joint_upper_currents import A,COST,ULTRA,read,check_stop,H,C,word_count,Q
from clebsch_colored_words import colours
from rank_three_quadratic_center import det,transpose

@cache
def orbit_count(free,pairs,m,adj):
    if not pairs:return colours(free,tuple(sorted((v for v in m if v),reverse=True)))
    q=pairs[-1];out=0
    for i,x in enumerate(m):
        if x<q:continue
        for j in range(i):
            if m[j]<q or not (adj[i]>>j)&1:continue
            r=list(m);r[i]-=q;r[j]-=q;out+=2*orbit_count(free,pairs[:-1],tuple(r),adj)
    return out
def get_tables():
    D=read(COST/'passive-ghost-indices.json')['tables'];tab={}
    for tag,t in D.items():tab[tuple(map(int,tag.split(',')))]=[(tuple(f),tuple(s),v) for f,s,v in t['filtered']]
    src=read(ULTRA/'clebsch-colored-word-index.json')['indices']
    indices={tuple(map(int,t.split(','))):[{tuple(map(int,k.split(','))):v for k,v in d.items()} for d in r] for t,r in src.items()}
    ph=read(A/'A0021-price-pooled.json')['phases'];old=read(A/'A0012-price.json')['rates_by_even_bin'];g=read(A/'A0012-grouped-price.json')['grouped_rate']
    detail=read(A/'A0021-ranktwo-flow.json')['raw_upper_detail'];by=defaultdict(list)
    for name,rec in detail.items():
        h,a,b,s,t=name.split(',');a,b=int(a),int(b)
        if h=='0':
            n=8-a-b;by[a,b].append((H if s=='H' else C,H if t=='H' else C,int(s=='H')+int(t=='H'),[n+5-r[0] for r in rec['bins']]))
    @cache
    def counts(tag,m,adj):
        data=indices[tag];plain=tuple(sorted(m,reverse=True))
        phys,fp,group=[word_count(z,plain) for z in data[:3]]
        num=sum(v*orbit_count(f,s,m,adj) for f,s,v in tab[tag]);assert num%24==0
        remaining=num//24-group
        assert 0<=remaining<=fp,(tag,m,adj,remaining,fp)
        return phys,remaining,group,fp
    @cache
    def fee(a,b,m,adj):
        n=sum(m);u=str(max(4,n+2+(n+2)%2));ans=[]
        for s,t,h,pens in by[a,b]:
            val=0
            for pen in pens:
                p,f,k,fp=counts((n,h,pen),m,adj)
                val+=min(p*ph[u]['physical']+f*ph[u]['FP'],p*old[u][0]+f*old[u][1])+k*g[u]
            ans.append((s,t,val,val))
        return ans
    return fee
def local(cen,axes,fee):
    u=(-4,0,2,3);a=(Q(1,21),0,0,0);hs=[tuple(map(Q,c)) for c in cen['centered_frequencies']]
    diff=[[bool(det(transpose([h,u,k,a]))) for k in hs] for h in hs]
    n=len(axes);allow=[[diff[i//2][j//2] and axes[i][0]*axes[j][1]!=axes[i][1]*axes[j][0] for j in range(n)] for i in range(n)]
    @cache
    def get(a,b,remaining):
        live=[i for i,m in enumerate(remaining) if m];live.sort(key=lambda i:remaining[i],reverse=True)
        m=tuple(remaining[i] for i in live);adj=tuple(sum(1<<k for k,j in enumerate(live) if allow[i][j]) for i in live)
        return fee(a,b,m,adj)
    return get
def main():
    p=argparse.ArgumentParser();p.add_argument('mode',choices=['pure','mixed']);z=p.parse_args();check_stop();tic=process_time()
    centers={'old':read(ULTRA/'rank-three-axis-centers.json')['centers'],'new':read(COST/'extended-color-centers.json')['centers']}
    hard=read(ULTRA/'rank-three-angular-rule.json')['hard_pairs'];shared=read(COST/'pool-multi-upper-dual-7-24-uniform.json')
    factors=read(COST/'upper-polarization-factors.json')['rows'];grouped=defaultdict(list);E=((1,0),(0,1));fee=get_tables();receipt=[]
    for r in factors:grouped[tuple(r['center'])].append(r)
    prior=read(COST/'mixed-upper-prices.json');old={(r['origin'],r['center'],tuple(r['repeated'])):r for r in prior['rows']}
    total=0;reference=0
    for entry in shared['centers']:
        origin,i=entry['origin'],entry['center'];cen=centers[origin][i];check_stop()
        if z.mode=='pure':
            get=local(cen,E*6,fee);cs=[tuple(occ) for occ,cost in entry['individual']]
            rs=base.prices(i,cen,get,hard,cs,located=True);pairs=[]
            for r,(occ,previous) in zip(rs,entry['individual']):
                assert tuple(occ)==r['counts'] and r['common']==0 and r['graph']<=previous+2
                pairs.append([occ,previous,r['graph']])
            amount=sum(r[2] for r in pairs);original=sum(r[1] for r in pairs);receipt.append(dict(origin=origin,center=i,individual=pairs))
        else:
            prices={};im=Images(cen,hard);rows=[];amount=original=0
            for r in grouped[origin,i]:
                rep=tuple(r['repeated']);pr=old[origin,i,rep];s=0
                for sc,vs in r['factored']:
                    legs=tuple(E[int(v==2)] for v in rep)+tuple(tuple(map(int,v)) for v in vs)
                    if legs not in prices:
                        get=local(cen,tuple(v for x in legs for v in (x,x)),fee)
                        with patch.object(base,'lines_at',lambda c,h:im.data(legs)):rr=base.prices(i,cen,get,hard,[(0,)*6],located=True)[0]
                        assert rr['common']==0;prices[legs]=rr['graph']
                    s+=prices[legs]
                assert s<=pr['offers']['factored']+2;amount+=s;original+=pr['offers']['factored'];rows.append([rep,pr['offers']['factored'],s])
            receipt.append(dict(origin=origin,center=i,cohorts=rows))
        total+=amount;reference+=original;print(z.mode,origin,i,'savings B',round((original-amount)/1e9,2),'CPU',round(process_time()-tic,1),flush=True)
    expected=shared['numerator'] if z.mode=='pure' else prior['numerators']['factored'];assert abs(reference-expected)<3
    result=dict(rows=receipt,numerator=total,previous_numerator=expected,common=shared['common'],full=total+shared['common'],saved=reference-total,cpu_s=process_time()-tic)
    check_stop();(COST/('passive-ghost-'+z.mode+'.json')).write_text(json.dumps(result,separators=(',',':'))+'\n','ascii')
    print('complete',z.mode,result['full'],'saved',result['saved'],'CPU',result['cpu_s'],flush=True)
if __name__=='__main__':main()
