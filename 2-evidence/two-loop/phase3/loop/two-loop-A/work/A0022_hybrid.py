"""Hybrid compiled/separated stationary plans chosen for each individual weight profile before the worst-case chart decision."""
from functools import cache
from time import perf_counter
import json,sys
import numpy as np
from A0013_angular_transfer import controls
from A0022_chart_prices import D,prepare,lookup
from A0022_angle_schedule import data
VARIANTS={'angular_only':('angular',1,0,False),'direct_only':('direct',1,0,False),
          'angular':('angular',1,0,True),'direct':('direct',1,0,True),
          'setup':('angular',1,10**7,True),'inflated':('angular',1.5,10**7,True),
          'double_rate':('angular',2,10**7,True)}
def result(opts,charges,mod):
    _,ceiling0=data()
    @cache
    def ceiling(s):return ceiling0(s)
    shared=sum(D('price-joint1')['period_setup']);opts=sorted(((max(opts[q,w,t]['per_row'] for q in range(3,r+1)),r,w,t,v) for (r,w,t),v in opts.items()),key=lambda a:(a[0],a[1],-a[2]))
    seen=[];rem=ceiling(());lower=0;lev=[]
    for p,r,w,t,v in opts:
        seen.append((r,w,t));n=ceiling(tuple(sorted(seen)));assert n<=rem
        if n<rem:
            lev.append(dict(rank=r,boost=w,second=t,rows=rem-n,per_row=p,cell=(rem-n)*p,maximum=v));lower+=(rem-n)*p
        rem=n
        if not n:break
    assert rem==0
    return dict(lower=lower,upper=charges['upper'],tomography=charges['tomography'],periods=shared,seconds=lower+charges['upper']+charges['tomography']+shared,allocations=lev)
def finish(portfolio):
    bb=lookup('expanded_cap')[0];c=D('compiler-price')['compiled_portfolio']
    angle=[v for d in (2,3) for v in D('angle-price-'+str(d))['rows'] if v['model']=='direct']
    out={}
    for tag,(nm,mult,ad,use) in VARIANTS.items():
        opt={}
        for v in portfolio:
            if v['variant']!=tag:continue
            key=v['rank'],v['level'],0
            if not key in opt or opt[key]['per_row']>v['per_row']:opt[key]=v
        for v in angle:
            w,t=divmod(v['boost'],100);key=v['rank'],w,t
            if not key in opt or opt[key]['per_row']>v['per_row']:opt[key]=dict(v,source='tilted separate')
        if use:
            for v in c:
                key=v['rank'],v['boost'],v['second']
                if not v['second'] or key not in opt:continue
                p=mult*v['per_row']+ad
                if p<opt[key]['per_row']:opt[key]=dict(v,per_row=p,source='tilted compiled normal')
        out[tag]=result(opt,bb['models']['supplied'] if nm=='angular' else bb['fully_direct'],tag)
    return out
def main():
    controls();t0=perf_counter();front=None if sys.argv[1]=='plain' else sys.argv[1]
    width=int(sys.argv[2]) if len(sys.argv)>2 else 18;port=[];candidates={}
    for r in range(3,8):
        for w in (2,4,6,8,10):
            for ch in ('mixed','form','metric'):
                controls();ang,direct,comp,o,lab,keys=prepare(ch,r,w,front)
                if len(o)==0:continue
                d=(3,3,2,2,1)[r-3]
                for tag,(nm,mult,ad,use) in VARIANTS.items():
                    sep=ang if nm=='angular' else direct
                    sc=np.minimum(sep,comp*mult+ad) if use else sep
                    i=int(np.argmax(sc));k=keys[o[i]];n=sum(map(int,k.split(',')));ws=lab[i,:n,:d].tolist()
                    port.append(dict(variant=tag,rank=r,level=w,chart=ch,outer=k,index=i,weights=ws,per_row=float(sc[i]),expanded=float(sep[i]),
                        compiled_raw=float(comp[i]),source='separate' if not use or sep[i]<=mult*comp[i]+ad else 'compiled'))
                    if tag not in ('angular','direct','inflated'):continue
                    for i in np.argsort(sc,kind='stable')[-width:]:
                        i=int(i);k=keys[o[i]];n=sum(map(int,k.split(',')));sig=d,w,ch,i
                        candidates[sig]=[d,w,ch,k,i,lab[i,:n,:d].tolist()]
                prepare.cache_clear()
    print(json.dumps(dict(frontier_source=front,chart_portfolio=port,candidates=list(candidates.values()),results=finish(port),
        seconds=perf_counter()-t0),separators=(',',':')))
if __name__=='__main__':main()
