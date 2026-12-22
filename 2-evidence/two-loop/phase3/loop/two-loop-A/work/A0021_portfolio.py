"""Auditable A20 optimization with external-geometry sharing and exact center-specific upper ledgers."""
from collections import Counter
from functools import cache
from itertools import product
from math import comb
from pathlib import Path
from time import perf_counter
import inspect,json,sys
import numpy as np
import A0020_price
from A0019_primitive_price import load,key
from A0020_neutral_price import tree
from A0012_generic_tree_inventory import currents
from A0013_angular_transfer import controls
from A0020_laurent_upper import profile
from A0019_upper_pencil import chart,upper_rows

@cache
def geometry(n,d):
    def e(b):return sum((-1)**(d-i)*comb(d,i)*(b+i)**n for i in range(d+1))
    identity=comb(d+2,2)*e(2);trans=e(2);cycle=2**n if not d else 0
    rev=comb(3,d)*e(0) if d<=3 else 0
    both=e(0) if d<=1 else 0
    z=identity+3*trans+2*cycle+rev+3*both+2*int(n==0 and d==0)
    assert z%12==0
    return z//12
def hist(n):return sum(geometry(n,d) for d in range(n+1))
def phases():
    out={};raw=load('A0021-pooled-period')['rows']
    for row in raw:
        n=row['valence'];a,b=row['numerator_seconds']
        p=load('A0012-multiray-cs-6') if n==10 else load('A0012-lower-periods-'+str(n))['families']['physical']['period']
        # Normalize to the earlier physical numerator timing for this identical fixture.
        # Charge the full two-polynomial accumulation time on every word, including FP.
        factor=max(1.,p['hodge_seconds']/a)
        out[n]=dict(physical=factor*(a+row['merge_seconds']),FP=factor*(b+row['merge_seconds']),
            common=factor*(row['Gaussian_seconds']+row['projective_seconds']),machine_factor=factor,
            unscaled=[a,b,row['merge_seconds'],row['Gaussian_seconds'],row['projective_seconds']])
    return out
def upper_batches():
    U=load('A0020-neutral-recoil');ids=chart()[0];slopes=upper_rows()[5];batches=[Counter(),Counter()]
    for sl,site in zip(slopes,U['rows']):
        _,worst=profile(sl[-1],ids,site)
        for h in (0,1):
            for z,num in tree(h)[1].items():
                n=sum(z);batches[h][key(z),key((n-2,2-z[0],z[0]))]+=num*16
            for m,r in worst.items():
                q=m.bit_count()
                for field in currents((h,2+q-h,0))[0]:
                    z=(int(field=='H'),8-q+int(field=='C'),0);n=sum(z)
                    color='generic' if r else key((n-1,1-z[0],z[0]))
                    batches[h][key(z),color]+=16*(1+(20+n)*r)
    ref=load('A0020-laurent-upper')['upper_raw_by_hist']
    for row,old in zip(batches,ref):
        grouped=Counter()
        for (k,c),v in row.items():grouped[k]+=231*v
        assert grouped==old
    return batches
def calculate(mode):
    controls();st=perf_counter();orbit=load('A0021-orbits')['units'];R=phases();groups=load('A0012-grouped-price')['grouped_rate'];sc=load('A0021-upper-screen')['data']
    base_rates=load('A0012-price')['rates_by_even_bin']
    portfolio={};upper=[Counter(),Counter()];detail=[{},{}]
    pooling=mode!='screen';batch=231 if mode=='pooled' else 1
    def tariff(k,counts,group,index=None):
        n=sum(map(int,k.split(',')));q=max(4,n+n%2);pf=R[q];p,f,g=counts
        old=sum(a*x for a,x in zip(counts,base_rates[str(q)]+[groups[str(q)]]))
        if not pooling:return old,dict(word_only=old)
        if index is None:
            geom=min(p+f,hist(n))
        else:
            geom=sum(min(geometry(n,e-3),sum(x[0]+x[1] for x in v)) for e,_,_,v in index)
        non=p*pf['physical']+f*pf['FP'];bub=g*groups[str(q)]
        stage=geom*pf['common']/group
        return min(old,non+bub+stage),dict(word_only=old,numerator=non,combined_bubble=bub,geometry_packets=geom,period=stage,shared_products=group)
    for k,rs in orbit.items():
        u,meta=tariff(k,rs['orbits'],1,rs['by_E'])
        portfolio[k]=dict(seconds=u,orbits=rs['orbits'],**{v:w for v,w in meta.items() if v!='seconds'})
    for h,oc in enumerate(upper_batches()):
        for (k,c),b in oc.items():
            count=orbit[k]['orbits'] if c=='generic' else sc[c]['after']
            u,parts=tariff(k,count,batch,orbit[k]['by_E'] if c=='generic' else None)
            upper[h][k]+=231*b*u
            detail[h][k+';'+c]=dict(batches_of_231=b,per_product=u,**parts)
    # Keep the released portfolio optimizer, all tomography thresholds and all
    # 350 weight patterns. The old upper is hi*local rates. Replace exactly that
    # table by the recorded batch-specific upper costs, leaving its integer counts.
    source=inspect.getsource(A0020_price.calculate)
    needle="pole=load('A0013-pole-price')['histogram']"
    assert source.count(needle)==1
    ctx=A0020_price.__dict__.copy()
    def read(k):
        raw=load(k)
        return dict(raw,per_local_vertex_price={k:v['seconds'] for k,v in portfolio.items()}) if k=='A0019-primitive-price-scalar' else raw
    ctx.update(load=read,hi_prices=upper)
    replacement="high=np.asarray([[d[k] for k in keys] for d in hi_prices],dtype=float)\n    "+needle
    exec(compile(source.replace(needle,replacement),str(Path(__file__).resolve()),'exec'),ctx)
    result=ctx['calculate']('final_ct_weight')
    return dict(stage=mode,phases=R,all_species_blind_geometries={n:[geometry(n,d) for d in range(n+1)] for n in range(2,11)},
        units=portfolio,upper_batches=detail,portfolio=result,seconds=perf_counter()-st)
if __name__=='__main__':print(json.dumps(calculate(sys.argv[1]),indent=2))

