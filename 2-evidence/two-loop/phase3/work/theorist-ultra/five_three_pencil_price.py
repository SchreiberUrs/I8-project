"""Exact propagator profiles and repeated-neutral graph tariff for the five-to-three recoil pencil."""
from clebsch_colored_forecast import tariffs,load,pins,ROOT
from clebsch_principal_pencil import maxjoin,plus
from rank_three_quadratic_center import RHO,PAT,Q,dot
from functools import cache
from collections import Counter
from itertools import product
import json,sys
def pencil(c):
    h=[tuple(map(Q,p)) for p in c['centered_frequencies']]
    @cache
    def chain(q):
        if not any(q):return {}
        p=[sum(a*v[j] for a,v in zip(q,h)) for j in range(4)]
        l,r=(dot(rho,p) for rho in RHO);assert l and r
        v=maxjoin(chain(q[:j]+(x-1,)+q[j+1:]) for j,x in enumerate(q) if x)
        root=-l/r;v[root]=v.get(root,0)+1
        return v
    return chain
def table(counts):
    return tuple(j for m,k in zip(PAT,counts) for j in (m-k,k))
@cache
def choices(t,maxn):
    return [x for x in product(*(range(v+1) for v in t)) if sum(x)<=maxn]
def collapse(x):return tuple(x[i]+x[i+1] for i in range(0,len(x),2))
def run(save):
    c=load(ROOT,'rank-three-axis-centers.json')['centers'];r=load(ROOT,'five-three-ordinary-exact.json');old=load(ROOT,'clebsch-colored-forecast.json')
    hard=load(ROOT,'rank-three-angular-rule.json')['hard_pairs'];assert list(map(len,hard))==[2,2]
    get=tariffs();centers={tuple(z['color_pair']):pencil(z) for z in c}
    @cache
    def cost(a,b,m):return get(0,a,b,m,2)[0]
    K=10;upper=0;angles=0;tot=Counter();full=Counter();loc=Counter();direct=Counter();rootset=set();sites={};solos=[]
    for pair,count in r['support']:
        g=tuple(pair);ch=centers[g];t=table(count);allr={};solo=0
        for x in choices(t,4):
            yy=tuple(a-b for a,b in zip(t,x));px=ch(collapse(x))
            for y in choices(yy,2):
                a,b=sum(x),sum(y);mult=tuple(sorted((i-j for i,j in zip(yy,y) if i>j),reverse=True))
                py=ch(collapse(y));prof=plus(px,py);d=sum(prof.values())
                for u,n in prof.items():allr[u]=max(allr.get(u,0),n)
                k=1+d if all(m==1 for m in prof.values()) else 2*K+d
                price=cost(a,b,mult);solo+=get(0,a,b,mult,1)[0];tot[a+b]+=4*k*price
                full[a+b]+=4*price;loc[a+b]+=4*k
        deg=sum(allr.values());nodes=2*K+deg;upper+=4*nodes;angles+=4;rootset.update(allr);sites[g]=nodes
        direct[nodes]+=4;solos.append(solo)
    rootset|={1/x for x in rootset};safe=[];j=0
    while len(safe)<max(direct):
        if Q(j) not in rootset:safe.append(j)
        j+=1
    result=dict(input_sha256=pins,normal_pole_order_ceiling=K,hard_terms_per_recoil=list(map(len,hard)),color_pairs=len(c),strict_products=angles,upper_elementary_products=upper,
        nodes_per_pair={str(g):v for g,v in sites.items()},regular_integer_nodes=safe,distinct_regular_pencil_tuples=sum(2*n for n in sites.values()),number_of_distinct_mass_roots=len(rootset),nodes_distribution=direct,
        upper_graph_seconds_by_mergers=tot,upper_graph_seconds=sum(tot.values()),upper_unshifted_graph_seconds_by_mergers=full,upper_local_evaluations_by_mergers=loc,
        one_isolated_upper_seconds=[min(solos),sum(solos)/len(solos),max(solos)],lower_products=old['lower_support'],complete_product_capacity=upper+old['lower_support'],
        lower_graph_seconds=old['lower_graph_seconds'],lower_period_seconds=old['lower_period_seconds'],complete_forecast_seconds=sum(tot.values())+old['lower_graph_seconds']+old['lower_period_seconds'])
    if save:(ROOT/'five-three-pencil-price.json').write_text(json.dumps(result,indent=2)+'\n',encoding='ascii')
    print(json.dumps({k:v for k,v in result.items() if k not in ('input_sha256','regular_integer_nodes','nodes_per_pair')},indent=2),flush=True)
if __name__=='__main__':run('--save' in sys.argv)

