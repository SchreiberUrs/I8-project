"""Price actual off-shell single mergers by the charge of each remaining quantum leg."""
from collections import Counter
from functools import cache
from itertools import combinations
from time import perf_counter
import json,sys
from A0019_primitive_price import load,key
from A0020_weighted_trees import W
from A0012_tree_transport import root
from A0021_lower_flow import read_hist
from A0013_angular_transfer import controls

@cache
def channels(k,weights):
    word=''.join(x*c for x,c in zip('HCS',map(int,k.split(','))));n=len(word);out=Counter()
    for i,j in combinations(range(n),2):
        w=weights[i]+weights[j]
        for x,allowed in zip('HCS',W):
            if w not in allowed or not root(word[i]+word[j]+x):continue
            vals={s:[] for s in 'HCS'}
            for t,(s,a) in enumerate(zip(word,weights)):
                if t not in (i,j):vals[s].append(a)
            vals[x].append(w);ks=key(tuple(len(a) for a in vals.values()));ww=tuple(v for a in vals.values() for v in sorted(a))
            out[ks,ww]+=1
    return out
def sequence():
    u=load('A0021-price-pooled')['units'];g=load('A0012-grouped-price')['grouped_rate'];ph=load('A0021-rank4-price')['paired_rank_four_phases']
    def price(k):
        p,f,b=u[k]['orbits'];n=sum(map(int,k.split(',')));v=str(max(4,n+n%2));x=ph[v]
        return p*x['physical']+f*x['FP']+b*g[v]
    rate={k:price(k) for k in u};importance=Counter();allcases=0;placements=0
    for f,t in [('principal-price','A0020-weighted-trees'),('mixed-price-flow','A0021-mixed-trees')]:
        p=load('A0021-'+f)['models']['angular,supplied_duals'];mask=p['interpolated'];rows=load(t)['rows']
        corrections={}
        if f=='principal-price':
            for tag in ('tight','4-1-4','7-0-2','6-1-2'):
                d=load('A0021-lower-flow-'+tag)
                for a in d['rows']:corrections[d['hist'],tuple(a['weights'])]=a
        else:
            for a in load('A0021-mixed-screen')['rows']:corrections[a['hist'],tuple(a['weights'])]=a
        tab=[]
        for k,w,y in rows:
            w=tuple(w);n=len(w)
            if n!=9:continue
            b=channels(k,w);cnt=Counter()
            for (s,v),m in b.items():cnt[s]+=m
            assert all(y[s]==m for s,m in cnt.items()) and all(cnt[s]==m for s,m in y.items() if sum(map(int,s.split(',')))==n-1)
            allcases+=1;placements+=sum(cnt.values());pr=sum(rate[s]*m for s,m in y.items() if s not in mask)
            if (k,w) in corrections and k not in mask:
                z=corrections[k,w]['orbits'];v=ph['10'];pr+=z[0]*v['physical']+z[1]*v['FP']+z[2]*g['10']-rate[k]
            tab.append((pr,k,w,b))
        mx=max(z[0] for z in tab)
        for pr,k,w,b in tab:
            if pr<0.83*mx:continue
            # Rank the distinct inputs by the expense of their contribution to a near-maximal row.
            for q,m in b.items():
                if q[0] in mask:continue
                z=pr/mx
                importance[q]=max(importance[q],m*rate[q[0]]*z**12)
    return sorted(importance,key=lambda q:(-importance[q],q)),allcases,placements
def main():
    st=perf_counter();seq,n,m=sequence();a,b=map(int,sys.argv[1:]);out=[]
    for k,w in seq[a:b]:
        controls();word=''.join(s*x for s,x in zip('HCS',map(int,k.split(','))))
        z=read_hist(word,w,False);z['hist']=k;out.append(z)
    print(json.dumps(dict(priority_range=[a,b],complete_outer_cases_checked=n,one_merger_placements_recounted=m,
        distinct_priority_candidates=len(seq),rows=out,next_candidates=seq[b:b+5],
        scope='One off-shell ordinary current. All pure-metric transverse-traceless simplifications are disabled in this pass. Uncomputed inner weights retain the original species tariff.',
        seconds=perf_counter()-st),indent=2))
if __name__=='__main__':controls();main()

