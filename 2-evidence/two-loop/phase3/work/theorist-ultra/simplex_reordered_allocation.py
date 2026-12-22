"""Replay the full A22 kernel-capacity schedule and order verified offers by their new prices."""
from simplex_dictionary_allocation import *
from A0022_angle_schedule import data
from functools import lru_cache

def price(source):
    f=load(TRACK/f'A0022-{source}.json');return f

def baseline():
    opts={}
    def add(key,c,label):
        if key not in opts or c<opts[key][0]:opts[key]=float(c),label
    for v in price('hybrid-extended')['chart_portfolio']:
        if v['variant']=='direct':add((v['rank'],v['level'],0),v['per_row'],'archived-'+v['chart'])
    for dim in (2,3):
        for v in price('angle-price-'+str(dim))['rows']:
            if v['model']=='direct':
                w,t=divmod(v['boost'],100);add((v['rank'],w,t),v['per_row'],'tilted')
    for v in price('compiler-price')['compiled_portfolio']:
        key=v['rank'],v['boost'],v['second']
        if v['second'] and key in opts:add(key,v['per_row'],'compiled tilt')
    for tag,r,w,t,c,n,a,f in price('number-select')['per_arity_envelopes']:
        if tag=='direct':add((r,w,t),c,a)
    return opts

def additional():
    prior=defaultdict(list)
    for (n,f,w,r,a,tag),v in price('number-select')['per_chart']:
        if tag=='direct':prior[n,w,r].append((v[0],a))
    for source in ('simplex-expanded-price','simplex-mixed-price','simplex-metric-form-price','simplex-three-metrics-price'):
        for key,v in load(ROOT/(source+'.json'))['per_charge_caps'].items():
            w,r,f,a=ast.literal_eval(key);prior[9,w,r].append((v[0],v[1]))
    return prior

def add_offers(opts,prior):
    # Arity n cannot have a first homogeneous Ward contact above |w|=2n-8.
    # This follows from the 16 required and 16 excluded oscillator occupations.
    for (r,w,t) in list(opts):
        if t:continue
        choices=[]
        for n in range(4,10):
            if prior[n,w,r]:choices.append(min(prior[n,w,r]))
            elif w<=2*n-8:break
            else:choices.append((0,'charge absent'))
        if len(choices)==6 and max(choices)[0]<opts[r,w,t][0]:opts[r,w,t]=max(choices)

def schedule(opts,ceiling):
    prices=sorted([(max(opts[q,w,t][0] for q in range(3,r+1)),r,w,t,tag) for (r,w,t),(v,tag) in opts.items()],key=lambda x:(x[0],x[1],-x[2]))
    rem=ceiling(());seen=[];cells=[];total=0.
    for c,r,w,t,tag in prices:
        seen.append((r,w,t));new=ceiling(tuple(sorted(seen)))
        assert new<=rem
        if new<rem:cells.append(dict(rank=r,weight=w,second=t,rows=rem-new,per_row=c,tag=tag));total+=c*(rem-new)
        rem=new
        if not rem:break
    assert rem==0
    return total,cells

def run(extra=()):
    controls,ceil=data();ceiling=lru_cache(None)(ceil)
    opts=baseline();ref=price('number-select')['results']['direct']
    orig,c0=schedule(opts,ceiling)
    assert abs(orig-ref['lower'])<10 and sum(v['rows'] for v in c0)==2746742,(orig,ref['lower'])
    prior=additional()
    for w,r,c,tag in extra:prior[9,w,r].append((c,tag))
    add_offers(opts,prior)
    new,cells=schedule(opts,ceiling)
    up=load(ROOT/'five-three-merger-species.json')['upper_seconds']
    pins[Path(__file__).name]=sha256(Path(__file__).read_bytes()).hexdigest()
    return dict(input_sha256=pins.copy(),old_lower=orig,new_lower=new,upper=up,periods=ref['periods'],
                total=new+up+ref['periods'],cells=cells)
if __name__=='__main__':
    z=run()
    if '--save' in sys.argv:(ROOT/'simplex-reordered-three-metrics.json').write_text(json.dumps(z,indent=2)+'\n',encoding='ascii')
    print('baseline',z['old_lower'],'reordered',z['new_lower'],'total',z['total'])

