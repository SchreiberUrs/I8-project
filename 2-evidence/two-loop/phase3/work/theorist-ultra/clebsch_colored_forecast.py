"""Price the rational principal part and raw target with exact repeated-neutral graph orbits."""
from clebsch_colored_words import word_count,ROOT,TRACK,load,pins
from clebsch_measurement_forecast import placements
from clebsch_principal_pencil import site,plus,K
from collections import Counter
from functools import cache
from fractions import Fraction as Q
from math import isclose
import json,sys
def tariffs():
    raw=load(ROOT,'clebsch-colored-word-index.json')
    lookup={tuple(map(int,tag.split(','))):[{tuple(map(int,k.split(','))):v for k,v in d.items()} for d in L] for tag,L in raw['indices'].items()}
    rp=load(TRACK,'A0021-price-pooled.json')['phases'];old=load(TRACK,'A0012-price.json')['rates_by_even_bin']
    groups=load(TRACK,'A0012-grouped-price.json')['grouped_rate']
    detail=load(TRACK,'A0021-ranktwo-flow.json')['raw_upper_detail'];rows={}
    for key,r in detail.items():
        h,a,b,x,y=key.split(',');h,a,b=map(int,(h,a,b))
        rows.setdefault((h,a,b),[]).append(((x=='H')+(y=='H'),[E for E,p,f,g,cap in r['bins']]))
    @cache
    def get(h,a,b,mults,share):
        n=sum(mults);e=n+2;v=str(max(4,e+e%2));total=0;counts=[0,0,0,0]
        for hh,Es in rows[h,a,b]:
            for E in Es:
                p,f,g,geo=[word_count(ix,mults) for ix in lookup[n,hh,e+3-E]]
                cap=min(p+f,geo);oldval=p*old[v][0]+f*old[v][1]+g*groups[v]
                newval=p*rp[v]['physical']+f*rp[v]['FP']+g*groups[v]+cap*rp[v]['common']/share
                total+=min(oldval,newval)
                counts=[a+b for a,b in zip(counts,(p,f,g,cap))]
        return total,tuple(counts)
    return get
def run(save=False):
    get=tariffs();d=load(ROOT,'clebsch-regular-detector.json');pure=load(ROOT,'clebsch-pure-form-exact.json');sel=Counter(r//4 for r in pure['selected_axis_rows'])
    pin=load(ROOT,'clebsch-principal-pencil.json')
    ts={int(g):[tuple(x for row in t for x in row) for t in val] for g,val in d['occupation_tables'].items()}
    multi=lambda z:tuple(sorted((q for q in z if q),reverse=True))
    keys={g:[(x,y,multi(z)) for x,y,z in set(k for t in T for k in placements(t))] for g,T in ts.items()}
    solos={g:[sum(get(0,sum(x[:3]),sum(y[:3]),multi(z),1)[0] for x,y,z in placements(t)) for t in T] for g,T in ts.items()}
    col=Counter();native=Counter();spl=Counter();graphs=[0]*4
    direct=0;isolated=[];raw_solo=0
    degs=iter(pin['table_degrees'])
    for i,(g,j) in enumerate(d['support']):
        _,chain=site(d,i)
        for it,v in enumerate(solos[g]):
            ii,k,deg=next(degs);assert (ii,k)==(i,it)
            direct+=4*(2*K+deg)*v;isolated.append(v);raw_solo+=4*v
        for x,y,m in keys[g]:
            a,b=sum(x[:3]),sum(y[:3]);key=a+b
            profile=plus(chain(x),chain(y));degree=sum(profile.values())
            samples=1+degree if all(q==1 for q in profile.values()) else 2*K+degree
            v,cn=get(0,a,b,m,2)
            col[key]+=4*samples*v;native[key]+=4*v;spl[key]+=(4+sel[i])*v
            for j,y0 in enumerate(cn):graphs[j]+=4*samples*y0
    u=sum(col.values());l=pin['lower_graph_tariff'];w=pin['lower_period_tariff'];nu=pin['required_upper_products']
    case=(3,2,1,1,1);top=[]
    for pen in (1,0):
        tab=load(ROOT,'clebsch-colored-word-index.json')['indices']['8,0,'+str(pen)]
        ix=[{tuple(map(int,k.split(','))):v for k,v in z.items()} for z in tab];top.append([word_count(z,case) for z in ix])
    res=dict(input_sha256=pins,standalone_pure_upper_range=[min(isolated),max(isolated)],standalone_pure_upper_occurrence_weighted_mean=raw_solo/10156,
        redesigned_upper_seconds_by_mergers=dict(sorted(col.items())),redesigned_upper_seconds=u,
        direct_recompute_each_upper_separately_seconds=direct,colored_graph_orbit_evaluation_occurrences=graphs,
        upper_direct_support=nu,amortized_upper_price=u/nu,lower_support=pin['lower_angular_capacity'],
        complete_product_ceiling=pin['total_ordinary_product_ceiling'],lower_graph_seconds=l,lower_period_seconds=w,complete_forecast_seconds=u+l+w,
        raw_normalized_upper_unshifted=sum(native.values()),raw_split_upper=sum(spl.values()),
        bare_ten_case=dict(neutral_multiplicities=case,physical_FP_grouped_geometry_E12_E13=top))
    if save:(ROOT/'clebsch-colored-forecast.json').write_text(json.dumps(res,indent=2)+'\n',encoding='utf-8')
    print(json.dumps({k:v for k,v in res.items() if k!='input_sha256'},indent=2))
if __name__=='__main__':run('--save' in sys.argv)

