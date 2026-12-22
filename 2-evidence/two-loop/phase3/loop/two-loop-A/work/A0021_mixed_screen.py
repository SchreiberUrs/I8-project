"""Screen the highest-priced mixed-quartet rows, retaining unscreened tariffs for every other row."""
from time import perf_counter
import json,sys
import numpy as np
from A0019_primitive_price import load
from A0021_lower_flow import read_hist
from A0013_angular_transfer import controls
def priority():
    orig=load('A0021-mixed-price');units=load('A0021-price-pooled')['units'];ref=orig['models']['angular,supplied_duals']
    mask=ref['interpolated'];rank4=load('A0021-rank4-price')['paired_rank_four_phases']
    prices=[rank4,orig['rank_five_phases'],load('A0021-price-pooled')['phases']];group=load('A0012-grouped-price')['grouped_rate']
    def unit(k,r):
        v=units[k];n=sum(map(int,k.split(',')));s=str(max(4,n+n%2));x=prices[r][s];p,f,g=v['orbits']
        return p*x['physical']+f*x['FP']+g*group[s]
    tariffs=[{k:unit(k,r) for k in units if k not in mask} for r in range(3)]
    rows=[]
    for i,(k,w,v) in enumerate(load('A0021-mixed-trees')['rows']):
        scores=[sum(x*y.get(t,0) for t,x in v.items()) for y in tariffs]
        rows.append((i,k,w,scores))
    top=[max(z[3][r] for z in rows) for r in range(3)]
    return sorted(rows,key=lambda z:(-max(v/m for v,m in zip(z[3],top)),z[0]))
def main():
    controls();st=perf_counter();rows=priority();start,stop=(list(map(int,sys.argv[1:]))+[0,12])[:2] if len(sys.argv)>1 else (0,12)
    if len(sys.argv)>1:assert len(sys.argv)==3
    out=[]
    for i,k,w,s in rows[start:stop]:
        controls();word=''.join(h*v for h,v in zip('HCS',map(int,k.split(','))))
        z=read_hist(word,w,True);z.update(hist=k,stationary_index=i,original_complete_scores=s);out.append(z)
    print(json.dumps(dict(prioritized_interval=[start,stop],eligible_rows=len(rows),rows=out,
        next_unscreened=[[i,k,w,s] for i,k,w,s in rows[stop:stop+5]],seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()

