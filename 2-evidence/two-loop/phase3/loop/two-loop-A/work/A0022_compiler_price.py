"""Normal-charge combined background word count, fixed graph rates and coefficient-setup sensitivity."""
from functools import cache
from time import perf_counter
import json
from A0022_all_normal import B,canonical
from A0022_angle_price import cases as double_cases,source
from A0022_angle_schedule import data
from A0022_price import price_phase
from A0019_primitive_price import load
from A0013_angular_transfer import controls
from B19_torus_trees import cases as ordinary
from A0022_weight_trees import cases as higher

def normalized(chart,w,t):
    if t:
        # Both first-axis projections are retained. The complete local word must pass each marginal screen.
        rows=double_cases(source()[chart],2,(w*100+t,))
        return {(canonical(s,[x[0] for x in weights]),canonical(s,[x[1] for x in weights])) for _,s,weights in rows}
    rows=ordinary(chart,1) if w==2 else higher(chart,1,w)
    return {(canonical(s,[x[0] for x in weights]),None) for s,weights in rows}

def main():
    controls();start=perf_counter();spec=[(w,0) for w in (2,4,6,8,10)]
    spec+=list(map(lambda x:divmod(x,100),(202,402,404,602,604,606,802,804,1002)))
    tab={}
    for name in ('compiled-all','compiled-extra'):
        tab.update({(h,tuple(v)):o for h,v,o in load('A0022-'+name)['rows']})
    phases=price_phase();grouped=load('A0012-grouped-price')['grouped_rate']
    @cache
    def cost(k,v,s,r):
        n=sum(map(int,k.split(',')));bin=str(max(4,n+n%2));o=tuple(tab[k,v])
        # The exact extra aligned-metric OS zeros use whichever axis is the tested one.
        # Second-axis marginal has different hard-H weights (both zero); use only if its canonical input is archived.
        if s is not None and s in tab:o=tuple(min(x,y) for x,y in zip(o,tab[s]))
        ph=phases[r-3][bin];return sum(x*y for x,y in zip(o,(ph['physical'],ph['FP'],grouped[bin]))),o
    compiled={}
    for w,t in spec:
        for ch in ('mixed','form','metric'):
            controls();pairs=normalized(ch,w,t)
            for r in range(3,8):
                if t and r==7:
                    # The comparison lives in Gr(2,4) at r=7. A double tilt is admitted as in the A22 tilted tariff bank.
                    pass
                winner=max(((cost(k,v,s,r)[0],k,v,s,cost(k,v,s,r)[1]) for (k,v),s in pairs),default=None)
                if winner is None:continue
                p,k,v,s,o=winner;key=r,w,t
                if key not in compiled or p<compiled[key]['per_row']:
                    compiled[key]=dict(rank=r,boost=w,second=t,chart=ch,outer=k,weights=v,second_axis=s[1] if s else None,
                         orbits=o,per_row=p,independent_marginals=len(pairs),source='summed stationary symbols')
    base=load('A0022-boost-reprice');Bf=json.loads((B/'B19-delivery-price.json').read_bytes());legs=json.loads((B/'B19-dressed-price.json').read_bytes())['rank_details']
    ref=load('A0022-price-joint1');angles=[v for d in (2,3) for v in load('A0022-angle-price-'+str(d))['rows'] if v['model']=='direct']
    _,ceiling0=data()
    @cache
    def ceiling(stage):return ceiling0(stage)
    def schedule(opts,upper,fit,shared):
        opts=sorted(((max(opts[q,w,t]['per_row'] for q in range(3,r+1)),r,w,t,v) for (r,w,t),v in opts.items()),key=lambda a:(a[0],a[1],-a[2]))
        seen=[];rem=ceiling(());lower=0;lev=[]
        for p,r,w,t,v in opts:
            seen.append((r,w,t));m=ceiling(tuple(sorted(seen)));assert m<=rem
            if m<rem:
                lev.append(dict(rank=r,boost=w,second=t,rows=rem-m,per_row=p,cell=(rem-m)*p,source=v['source'],chart=v['chart'],outer=v['outer'],orbits=v.get('orbits')))
                lower+=(rem-m)*p
            rem=m
            if not rem:break
        assert not rem
        return dict(lower=lower,upper=upper,tomography=fit,shared=shared,seconds=lower+upper+fit+shared,allocations=lev)
    outputs={}
    for nm,model in [('angular','supplied'),('direct',None)]:
        charges=Bf['models'][model] if model else Bf['fully_direct']
        old={(v['rank'],v['boost'],0):dict(v,source='separate stationary insertions') for k,v in base['best'].items() if k.endswith(','+nm)}
        for r,(p,v) in enumerate(zip(charges['whole_row_ceilings'],legs),3):
            old[r,2,0]=dict(rank=r,per_row=p,boost=2,chart=v['chart'],outer=v['outer'],source='separate stationary insertions')
        for v in angles:
            w,t=divmod(v['boost'],100);k=v['rank'],w,t
            if k not in old or v['per_row']<old[k]['per_row']:old[k]=dict(v,source='separate tilted insertions')
        shared=sum(ref['period_setup']);args=(charges['upper'],charges['tomography'],shared)
        restore=schedule(old,*args)
        assert restore['seconds']==load('A0022-angle-schedule')['results'][nm+',double']['seconds']
        models={}
        for mult,add in [(1,0),(1,10**6),(1,10**7),(1,10**8),(1,3*10**8),(1,10**9),(1.25,10**7),(1.5,10**7),(2,10**7),(3,10**7)]:
            hybrid={k:dict(v) for k,v in old.items()}
            for k,v in compiled.items():
                if k not in old:continue
                p=v['per_row']*mult+add
                if p<hybrid[k]['per_row']:hybrid[k]=dict(v,per_row=p)
            models[str(mult)+','+str(add)]=schedule(hybrid,*args)
        outputs[nm]=dict(expanded=restore,hybrid=models)
    print(json.dumps(dict(compiled_portfolio=list(compiled.values()),marginal_profiles=len(tab),results=outputs,
        interpretation='Compiled tariffs multiply measured separated-symbol rates by the stated inflation and add the indicated seconds per whole row. Exact word counts. Dense symbol assembly and an entire matched row are unmeasured. Separate-symbol schedule retained wherever cheaper.',
        seconds=perf_counter()-start),indent=2))
if __name__=='__main__':main()
