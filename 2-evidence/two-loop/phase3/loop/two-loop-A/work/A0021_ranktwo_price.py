"""Sharp neutral runs, two highest edge bins and actual one-charge branches on the rank-two upper."""
from collections import Counter
from math import comb
from itertools import product
from time import perf_counter
import inspect,json,sys
import numpy as np
import A0020_price
from A0012_generic_tree_inventory import currents
from A0021_upper_screen import census,unpack
from A0013_upper_prune import automaton
from A0021_portfolio import phases,geometry
from A0019_primitive_price import key,load
from A0013_angular_transfer import controls
def calculate(mode='initial'):
    assert mode in ('initial','flow','word')
    st=perf_counter();controls();src=load('A0021-neutral')['forbidden']
    graded=unpack(census(automaton(tuple(src+['S'*7,'wwww'])),True),True)
    orbit=load('A0021-orbits')['units'];base=load('A0021-price-screen' if mode=='word' else 'A0021-price-pooled');rp=phases()
    groups=load('A0012-grouped-price')['grouped_rate'];rates=load('A0012-price')['rates_by_even_bin']
    signed=load('A0012-signed-cs-word-0');sigfp=load('A0012-actual-fp-period')
    ready=load('A0013-upper-prune')['bins']
    oldbare=sum(v['seconds'] for v in ready.values());acted=[Counter(),Counter()];raw=[Counter(),Counter()]
    detail={};leading={};sp=(3,2)
    for h in (0,1):
        for a,b in product(range(5),range(3)):
            opts=[currents((0,a+1,0))[0],currents((h,b+1-h,0))[0]]
            for x,y in product(*opts):
                w0=min(3-a,2 if x=='H' else 3);w1=min(-1-b,2 if y=='H' else 3)
                if w0<(-2 if x=='H' else -3) or w1<(-2 if y=='H' else -3):continue
                if x=='S' or y=='S':raise AssertionError
                n=8-a-b;hh=int(x=='H')+int(y=='H');e=n+2;hist=key((hh,e-hh,0));v=max(4,e+e%2)
                price=rp[v];bins=[];local=0;wordonly=0;num=comb(8,a)*comb(8-a,b)
                for E in range(3,e+4):
                    if 2*(E-1)-3*n+w0+w1<0:continue
                    q=graded.get((n,2-hh,hh,E),[0,0,0]);p,f,g=map(int,q)
                    cap=min(p+f,geometry(e,E-3));common=price['common']*cap/231
                    old=p*rates[str(v)][0]+f*rates[str(v)][1]+g*groups[str(v)]
                    os=p*price['physical']+f*price['FP']+g*groups[str(v)]
                    local+=min(old,os+common);wordonly+=old
                    bins.append([E,p,f,g,cap])
                sites=12*16*231
                raw[h][hist]+=sites*num
                if a+b==0:
                    # The leading local graph is polynomial in its ten momenta. The negative-part
                    # interpolation is exactly its value on the single A12 chart, word by word.
                    val=sum(ready[('H' if h else 'C')+','+str(E)]['seconds'] for E in (12,13))
                    leading[h]=dict(reordered_signed_single_chart=val,straight_12_slopes=sites*local,
                        corrected_signed_bins={E:ready[('H' if h else 'C')+','+str(E)] for E in (12,13)})
                else:val=sites*num*(wordonly if mode=='word' else local)
                acted[h][hist]+=val
                detail[','.join(map(str,(h,a,b,x,y)))]=dict(outgoing_max_full_five_plane_weights=[w0,w1],
                    local_hist=hist,subtree_partitions=num,bins=bins,per_product=local,single_word_orbit_cost=wordonly,total=val)
    # The ten-field short-bubble zero, 26 species words and signed ghost determinants
    # have already been removed in the signed original-chart A13 price.
    assert abs(sum(z['reordered_signed_single_chart'] for z in leading.values())/oldbare-1)<1e-10
    rates0={k:z['seconds'] for k,z in base['units'].items()}
    def reader(k):
        d=load(k)
        return dict(d,per_local_vertex_price=rates0) if k=='A0019-primitive-price-scalar' else d
    def weighted(per,rows,charges,keys):
        if mode=='initial':return per
        lbs=load('A0021-lower-flow-5-0-4')['rows'];ix=keys.index('5,0,4')
        short={tuple(d['weights']):min(rates0['5,0,4'],d['seconds_per_read'] if mode!='word' else sum(x*y for x,y in zip(d['orbits'],rates['10']+[groups['10']]))) for d in lbs}
        for j,(hist,wt) in enumerate(zip(rows,charges)):
            if hist==(5,0,4):
                assert per[j,ix]==rates0['5,0,4']
                per[j,ix]=short[tuple(wt)]
        return per
    ctx=A0020_price.__dict__.copy();ctx.update(load=reader,hi_prices=acted,new_raw=raw,weighted_flow=weighted)
    old=inspect.getsource(A0020_price.calculate);needle="pole=load('A0013-pole-price')['histogram']";assert old.count(needle)==1
    src0="per=weighted_flow(per,rows,charges,keys)\n    hi=np.asarray([[d[k] for k in keys] for d in new_raw],dtype=np.int64)\n    high=np.asarray([[d[k] for k in keys] for d in hi_prices],dtype=float)\n    "+needle
    exec(compile(old.replace(needle,src0),__file__,'exec'),ctx)
    port=ctx['calculate']('final_ct_weight')
    for k in ('upper_raw_lower_constituents','total_mixed_dictionary','total','upper'):del port[k]
    # A product sums two single-charge trees; the graph ledger separately records all raw placements.
    return dict(tariff=mode,upper_single_charge_products=12*16*231*2,upper_tree_placements=sum(map(lambda z:sum(z.values()),raw)),
        original_chart_bare_products_after_interpolation=231*8*2,per_outer_raw=[dict(sorted(d.items())) for d in raw],
        lower_complete=port['lower'],leading=leading,raw_upper_costs=[dict(sorted(d.items())) for d in acted],
        raw_upper_detail=detail,portfolio=port,seconds=perf_counter()-st)
if __name__=='__main__':print(json.dumps(calculate(sys.argv[1] if len(sys.argv)>1 else 'initial'),indent=2))

