"""Exact one-charge CJS stress and Chern-Simons support on every strict five-to-three hard factor."""
from rank_three_angular_fields import hc,load,at,wedge,pad,stress,cs,Q,add,scale,RHO,PAT
from charged_killing_born import upper_pull
from clebsch_colored_words import word_count,ROOT,TRACK,pins
from clebsch_measurement_forecast import load as pinned
from functools import cache
from collections import Counter
from hashlib import sha256
import json,sys
def tariff():
    raw=pinned(ROOT,'clebsch-colored-word-index.json')
    ix={tuple(map(int,tag.split(','))):[{tuple(map(int,k.split(','))):v for k,v in d.items()} for d in L] for tag,L in raw['indices'].items()}
    rp=pinned(TRACK,'A0021-price-pooled.json')['phases'];old=pinned(TRACK,'A0012-price.json')['rates_by_even_bin'];group=pinned(TRACK,'A0012-grouped-price.json')['grouped_rate']
    detail=pinned(TRACK,'A0021-ranktwo-flow.json')['raw_upper_detail']
    @cache
    def price(leg,s,mult):
        key='0,1,0,'+s+',C' if leg==0 else '0,0,1,C,'+s
        e=9;v='10';z=0.
        for E,*_ in detail[key]['bins']:
            p,f,g,geo=[word_count(a,mult) for a in ix[7,int(s=='H'),e+3-E]]
            cap=min(p+f,geo);z+=min(p*old[v][0]+f*old[v][1]+g*group[v],p*rp[v]['physical']+f*rp[v]['FP']+g*group[v]+cap*rp[v]['common']/2)
        return z
    return price
def run(save):
    centers=pinned(ROOT,'rank-three-axis-centers.json')['centers'];rule=pinned(ROOT,'five-three-ordinary-exact.json');hh=pinned(ROOT,'rank-three-angular-rule.json')['hard_pairs'];f0=pinned(ROOT,'five-three-pencil-price.json')
    pairs={tuple(s['color_pair']):i for i,s in enumerate(centers)};a=(Q(1,21),0,0,0);u=(-4,0,2,3)
    get=tariff();words=Counter();seconds=Counter();full=0;tags={};strong={}
    for j,G in enumerate(hh):
        k0=(pad(tuple(hc.geom()[8])),pad(tuple(hc.geom()[9])))
        for axis,pair in enumerate(G):
            for leg,c in enumerate(pair):
                form={int(m):Q(w) for m,w in c.items()}
                C=upper_pull(form,scale(-1,RHO[j]));F=wedge(k0[leg],C)
                assert all(sum(1 if i<5 else -1 if i<10 else 0 for i in range(11) if m>>i&1)==(4 if leg==0 else 0) for m in F)
                strong[j,axis,leg]=F
    for ic,c in enumerate(centers):
        for i,p in enumerate(c['centered_frequencies']):
            h=pad(tuple(map(Q,p))); 
            for b,rep in enumerate((u,a)):
                C=hc.form(h[:5],rep+(0,));N=wedge(h,C)
                for (j,axis,leg),F in strong.items():
                    H0=stress(F,N);C0=cs(F,N);tags[ic,i,b,j,axis,leg]=bool(H0),bool(C0)
    for pair,c in rule['support']:
        ic=pairs[tuple(pair)];t=tuple(n for x,m in zip(c,PAT) for n in (m-x,x))
        for k,count in enumerate(t):
            if not count:continue
            m=tuple(sorted((v-int(z==k) for z,v in enumerate(t) if v>int(z==k)),reverse=True));i,b=divmod(k,2)
            for j,axis,leg in strong:
                for ok,s in zip(tags[ic,i,b,j,axis,leg],('H','C')):
                    p=2*get(leg,s,m);full+=p
                    words[leg,s,ok]+=1;seconds[leg,s,ok]+=p
    old=f0['upper_graph_seconds'];assert abs(full/f0['upper_graph_seconds_by_mergers']['1']-1)<1e-11
    cut=sum(v for (l,s,k),v in seconds.items() if not k)
    z=dict(input_sha256=pins,uncut_single_merger_seconds=full,saved_seconds=cut,remaining_single_merger_seconds=full-cut,upper_seconds=old-cut,complete_seconds=f0['complete_forecast_seconds']-cut,
           occurrence_by_leg_species_nonzero={str(k):v for k,v in sorted(words.items())},seconds_by_leg_species_nonzero={str(k):v for k,v in sorted(seconds.items())})
    if save:(ROOT/'five-three-merger-species.json').write_text(json.dumps(z,indent=2)+'\n',encoding='ascii')
    print(json.dumps({k:v for k,v in z.items() if k!='input_sha256'},indent=2))
if __name__=='__main__':run('--save' in sys.argv)

