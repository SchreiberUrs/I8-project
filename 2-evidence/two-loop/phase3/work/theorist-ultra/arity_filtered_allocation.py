"""Nest absolute and projected-arity filtrations while buying separate rank/weight families at each arity."""
from simplex_reordered_allocation import *
from itertools import groupby

def calc(save):
    R,ceiling0=data();ceil=lru_cache(None)(lambda s:ceiling0(s,True))
    orig=load(ROOT/'simplex-physical-triplet-allocation.json');prior=additional();common=baseline()
    for w,r,label,p,h in orig['per_family_prices']:prior[9,w,r].append((p,label))
    def proposals(n):
        opts=common.copy()
        for (r,w,t),v in common.items():
            if t:continue
            if prior[n,w,r]:
                best=min(prior[n,w,r])
                if best[0]<v[0]:opts[r,w,t]=best
        return {(r,w,t):(max(opts[q,w,t][0] for q in range(3,r+1)),v[1]) for (r,w,t),v in opts.items()}
    offers={n:proposals(n) for n in R0}
    events=sorted((p,n,r,w,t,tag) for n,opts in offers.items() for (r,w,t),(p,tag) in opts.items())
    def bound(stages):
        absolute={};angular={}
        for n in R0:
            _,aa,gg=ceil(tuple(sorted(stages[n])));absolute[n]=aa[n];angular[n]=gg.get(n,0)
        mixed={k:int(k>=4)+sum(absolute[n] for n in R0 if n<=k)+sum(angular[n] for n in R0 if n>k) for k in range(3,10)}
        return min(mixed.values()),absolute,angular,mixed
    stages={n:[] for n in R0};rem,_,__,___=bound(stages);cap=rem;cells=[];price=0.
    for rate,group in groupby(events,key=lambda e:e[0]):
        bought=[]
        for p,n,r,w,t,tag in group:
            stages[n].append((r,w,t));bought.append([n,r,w,t,tag])
        val,aa,gg,hh=bound(stages);assert val<=rem
        if val<rem:
            price+=(rem-val)*rate;cells.append(dict(rows=rem-val,remain=val,tariff=rate,added=bought,absolute=aa,angular=gg,cut_bounds=hh))
        rem=val
        if not rem:break
    assert rem==0 and cap<=2746742
    oldprice=orig['new_lower'];up=orig['upper'];period=orig['periods']
    pins[Path(__file__).name]=sha256(Path(__file__).read_bytes()).hexdigest()
    for file in ('angle_schedule.py','support.json','three-parity.json','high-weight.json','angular-grades.json','A0021-lowrank.json'):
        p=TRACK/(file if file.startswith('A00') else ('A0022_'+file if file.endswith('.py') else 'A0022-'+file));pins[p.name]=sha256(p.read_bytes()).hexdigest()
    z=dict(input_sha256=pins,starting_capacity=cap,previous_lower=oldprice,lower=price,savings=oldprice-price,upper=up,periods=period,
           total=price+up+period,cells=cells,all_stages=events)
    if save:(ROOT/'arity-filtered-allocation.json').write_text(json.dumps(z,indent=2)+'\n',encoding='ascii')
    print('capacity, lower, saving, total, cells',cap,price,oldprice-price,z['total'],len(cells))
    print([(q['rows'],round(q['tariff']/1e9,7),q['added'][0][:4]) for q in cells if q['rows']>=1000])
    return z
R0=range(4,10)
if __name__=='__main__':calc('--save' in sys.argv)
