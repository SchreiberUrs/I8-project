"""A rational split normal pencil whose two complex projector poles avoid all charged masses.
Reports complete-product support and local-graph tariffs; never evaluates a singular tree.
"""

from clebsch_measurement_forecast import ROOT,load,costs,placements,pins

from collections import Counter
from functools import cache
from fractions import Fraction as Q
from itertools import product
from math import gcd,lcm
from time import monotonic
import json,sys
RHO=((21,-84,-15,38),(21,-84,-27,46))
H=(4,2,2,3)
K=11
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def maxjoin(parts):
    out={}
    for part in parts:
        for r,c in part.items():
            if c>out.get(r,0):out[r]=c
    return out
def plus(a,b):
    z=a.copy()
    for r,c in b.items():z[r]=z.get(r,0)+c
    return z
def zeros(x):return all(v==0 for v in x)
def site(d,i):
    g,frame=d['support'][i];mp=d['center_maps'][i];ell=tuple(map(Q,mp['ell']));delta=mp['delta']
    f=d['frames'][str(frame)]
    cell=[]
    for v in f:
        kv=tuple(x+dot(ell,v)*y for x,y in zip(v,delta))
        cell.append(tuple(dot(r,kv) for r in RHO))
    scale=lcm(*(t.denominator for pair in cell for t in pair));mat=[tuple(int(t*scale) for t in pair) for pair in cell]
    @cache
    def root(x):
        a=sum(v*z[0] for v,z in zip(x,mat));b=sum(v*z[1] for v,z in zip(x,mat))
        assert a and b,('unexpected mass pole at original chart or infinity',i,x)
        v=gcd(a,b)*(1 if b>0 else -1)
        return -a//v,b//v
    @cache
    def chain(x):
        if zeros(x):return {}
        alternatives=[]
        for j in range(3):
            if not x[j]:continue
            for k in range(3,6):
                if not x[k]:continue
                p=list(x);p[j]-=1;p[k]-=1
                alternatives.append(chain(tuple(p)))
        out=maxjoin(alternatives);r=root(x);out[r]=out.get(r,0)+1
        return out
    return root,chain
@cache
def margin(z):
    return tuple(sum(z[j:j+3]) for j in (0,3,6))+tuple(sum(z[j::3]) for j in range(3))
@cache
def subtypes(z):
    return [x for x in product(*(range(a+1) for a in z)) if 0<sum(x)<=4]
def direct_profile(t,root):
    # On an individual Fourier product the one-charge subset has to be a submultiset of that table.
    chain={tuple([0]*9):{}}
    for x in sorted(subtypes(t),key=sum):
        low=[]
        for p,n in enumerate(x):
            if n:
                y=list(x);y[p]-=1;low.append(chain[tuple(y)])
        z=maxjoin(low);v=root(margin(x));z[v]=z.get(v,0)+1;chain[x]=z
    # Combine only disjoint charged branches. All submultiplicities are ordinary bosonic placements.
    zero=(0,)*9;full={}
    for x,rx in chain.items():
        left=tuple(a-b for a,b in zip(t,x))
        for y in (zero,*[a for a in subtypes(left) if sum(a)<=2]):
            for v in rx.keys()|chain[y].keys():
                m=rx.get(v,0)+chain[y].get(v,0)
                if full.get(v,0)<m:full[v]=m
    return full
def run(limit=None,save=False):
    d=load(ROOT,'clebsch-regular-detector.json');p=costs();st=monotonic()
    occ={int(k):[tuple(x for line in t for x in line) for t in val] for k,val in d['occupation_tables'].items()}
    keys={g:sorted(set(k for t in ts for k in placements(t))) for g,ts in occ.items()}
    direct=Counter();sites=Counter();local=Counter();nloc=Counter();drange=Counter();allroots=set();classes=Counter()
    example=None;imax=0;prefix=[]
    for i,(g,j) in enumerate(d['support'][:limit]):
        root,chain=site(d,i)
        for ii,t in enumerate(occ[g]):
            prof=direct_profile(t,root);deg=sum(prof.values());upper=2*K+deg
            sites[upper]+=4;allroots.update(prof);drange[deg]+=1
            if example is None:example=sorted(prof.items())
            prefix.append([i,ii,deg])
        # Mass denominators here cover all subtrees in each Fourier-current coefficient, including
        # attachments arising from different occupation tables. A real-root principal part costs
        # two local numerators at a single merger. Larger classes use regular interpolation.
        for x,y,z in keys[g]:
            a,b=sum(x[:3]),sum(y[:3]);k=a+b
            profile=plus(chain(x),chain(y))
            degree=sum(profile.values())
            n=1+degree if all(m==1 for m in profile.values()) else 2*K+degree
            local[k]+=4*p[0,a,b,2]*n;nloc[k]+=4*n;classes[k]+=4;imax=max(imax,n)
        if (i+1)%35==0:print('priced ensembles',i+1,round(monotonic()-st,2),flush=True)
    allroots|={(b*(1 if a>0 else -1),abs(a)) for a,b in allroots}
    nodes=[];j=0
    while len(nodes)<max(sites):
        if (j,1) not in allroots:nodes.append(j)
        j+=1
    upper=sum(k*n for k,n in sites.items());upcpu=sum(local.values());lowcpu=3.64882e15;periods=5.73542e12
    rec=dict(input_sha256=pins,normal_denominator='1+t^2',pole_order_ceiling=K,
        rhos=RHO,common_target_normal_a=['1/21','0','0','0'],
        comparison_normal_vectors=['u = e4 + H/2','v(t)=f4-(a+t*b_j)/(1+t^2)'],
        b_first=['-1/6','0','-1/6','0'],b_second=['1/6','0','1/6','0'],
        table_degrees=prefix,ordinary_observations_by_nodes=dict(sorted(sites.items())),
        required_upper_products=upper,table_minmax_real_denominator_degree=[min(drange),max(drange)],
        number_distinct_real_poles_in_either_direction=len(allroots),common_regular_nodes=nodes,
        first_propagator_poles=[[list(r),v] for r,v in example],max_local_samples=imax,
        local_tariff_by_attached_neutrals=dict(sorted(local.items())),all_local_seconds=upcpu,
        local_keys_by_attached_neutrals=dict(sorted(classes.items())),
        local_key_sample_count=dict(sorted(nloc.items())),
        lower_angular_capacity=2746742,total_ordinary_product_ceiling=upper+2746742,
        lower_graph_tariff=lowcpu,lower_period_tariff=periods,complete_graph_forecast=upcpu+lowcpu+periods)
    a=(Q(1,21),0,0,0);b=tuple(map(Q,rec['b_first']))
    assert dot(RHO[0],b)==-1 and dot(RHO[1],b)==1 and all(dot(r,a)==1 and dot(r,H)==0 for r in RHO)
    if save:(ROOT/'clebsch-principal-pencil.json').write_text(json.dumps(rec,indent=2)+'\n',encoding='utf-8')
    print(json.dumps({k:v for k,v in rec.items() if k not in ('input_sha256','table_degrees','common_regular_nodes','ordinary_observations_by_nodes','first_propagator_poles')},indent=2))
if __name__=='__main__':run(next((int(a) for a in sys.argv[1:] if not a.startswith('--')),None),'--save' in sys.argv)



