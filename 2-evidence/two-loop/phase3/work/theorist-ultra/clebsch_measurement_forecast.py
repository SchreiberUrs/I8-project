"""Stationary Fourier placement census and a transfer of archived two-loop timings.
All graph times are forecasts. No loop numerator or compatibility dual is evaluated here.
"""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import cache
from hashlib import sha256
from itertools import product
from math import factorial, prod, isclose
from pathlib import Path
import json, sys

ROOT = Path(__file__).resolve().parent
TRACK = ROOT.parent.parent / 'loop' / 'two-loop-A' / 'work'
pins = {}
def load(folder, name):
    data = (folder / name).read_bytes()
    pins[name] = sha256(data).hexdigest()
    return json.loads(data)

def margins(t):
    return tuple(sum(t[j:j+3]) for j in (0,3,6)) + tuple(sum(t[j::3]) for j in range(3))

@cache
def subs(t, bound):
    return tuple(a for a in product(*(range(min(bound,x)+1) for x in t)) if sum(a)<=bound)

def placements(t):
    for x in subs(t,4):
        u = tuple(i-j for i,j in zip(t,x))
        for y in subs(u,2):
            r = tuple(i-j for i,j in zip(u,y))
            yield margins(x), margins(y), r

def tally(keys,discount):
    result = Counter()
    for x,y,r in keys:
        w = Q(1, prod(factorial(a) for a in r)) if discount else 1
        result[sum(x[:3]),sum(y[:3])] += w
    return result

def costs():
    detail = load(TRACK,'A0021-ranktwo-flow.json')['raw_upper_detail']
    rp = load(TRACK,'A0021-price-pooled.json')['phases']
    old = load(TRACK,'A0012-price.json')['rates_by_even_bin']
    group = load(TRACK,'A0012-grouped-price.json')['grouped_rate']
    prices = defaultdict(float)
    for key,row in detail.items():
        h,a,b,x,y=key.split(',');h,a,b=map(int,(h,a,b))
        e = 10-a-b
        v = str(max(4,e+e%2))
        def elementary(nshare):
            result = 0
            for E,p,f,g,c in row['bins']:
                single = p*old[v][0]+f*old[v][1]+g*group[v]
                shared = p*rp[v]['physical']+f*rp[v]['FP']+g*group[v]+c*rp[v]['common']/nshare
                result += min(single,shared)
            return result
        assert isclose(elementary(231),row['per_product'],rel_tol=1e-12,abs_tol=1e-8)
        for nshare in (1,2,231):
            prices[h,a,b,nshare] += elementary(nshare)
    return prices

def run(save=False):
    detector = load(ROOT,'clebsch-regular-detector.json')
    pure = load(ROOT,'clebsch-pure-form-exact.json')
    joint = load(ROOT,'clebsch-joint-nodal-exact.json')
    prices = costs()
    occup = {int(k):[tuple(v for row in t for v in row) for t in ts] for k,ts in detector['occupation_tables'].items()}
    support = [g for g,i in detector['support']]
    selected = Counter(i//4 for i in pure['selected_axis_rows'])
    legacy = Counter(i for i,node in joint['pairs'])
    cached = {}
    single = {}
    for g,ts in occup.items():
        per = [list(placements(t)) for t in ts]
        union = {key for table in per for key in table}
        for disc in (False,True):
            cached[g,disc] = tally(union,disc)
        single[g] = [tally(z,False) for z in per]
    def tariff(c,h,s):
        return sum(float(v)*prices[h,a,b,s] for (a,b),v in c.items())
    def report(which):
        products=0; ensembles=0; totals=Counter(); bounds=[]; by=Counter()
        for i,g in enumerate(support):
            axes = {0:4} if which=='packed' else {0:4+selected[i]} if which=='split' else {0:8*legacy[i],1:8*legacy[i]}
            for h,n in axes.items():
                ensembles += n; products += n*len(occup[g])
                unc = [tariff(c,h,1) for c in single[g]]
                totals['standalone_sum'] += n*sum(unc);bounds.extend(unc)
                for disc,k in ((False,'pooled_full_labels'),(True,'pooled_stabilizer_free_model')):
                    totals[k] += n*tariff(cached[g,disc],h,2)
                for (a,b),t in cached[g,False].items():
                    by[a+b] += n*t*prices[h,a,b,2]
        return dict(ensemble_axis_species_observations=ensembles,elementary_product_occurrences=products,
          standalone_minmax=[min(bounds),max(bounds)],standalone_mean=totals['standalone_sum']/products,
          estimated_seconds=dict(totals),amortized_full_labels=totals['pooled_full_labels']/products,
          pooled_cost_by_number_of_attached_neutrals=dict(sorted(by.items())))
    rates = {n:report(n) for n in ('packed','split','legacy')}
    assert rates['split']['elementary_product_occurrences']==12722 and rates['packed']['elementary_product_occurrences']==10156
    lower_n=2746742; lower_cpu=3.64882e15; separate=5.15130e15; periods=5.73542e12
    scenarios={}
    up=rates['split']['estimated_seconds']['pooled_full_labels']
    for share in (0.1,1,10):
        count=round(lower_n*share)
        scenarios[str(share)] = dict(lower_products=count,total_products=count+12722,
             total_graph_and_period_cpu=up+share*(lower_cpu+periods))
    rec=dict(input_sha256=pins,number_of_tables_per_margin={g:len(q) for g,q in occup.items()},
       union_coefficient_keys_per_margin={g:sum(cached[g,False].values()) for g in occup},
       rates=rates,lower_proxy=dict(readings=lower_n,compiled_per_product=lower_cpu/lower_n,
       separate_per_product=separate/lower_n,shared_period_seconds=periods,compiled_seconds=lower_cpu,
       separate_seconds=separate),conditional_complete_scenarios=scenarios)
    if save:(ROOT/'clebsch-measurement-forecast.json').write_text(json.dumps(rec,indent=2)+'\n',encoding='utf-8')
    print(json.dumps({k:v for k,v in rec.items() if k!='input_sha256'},indent=2))
if __name__=='__main__':run('--save' in sys.argv)


