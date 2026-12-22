"""Prices for the interpolated upper and the closed-plane lower calibration."""
from collections import Counter
from math import prod
from pathlib import Path
from time import perf_counter
import json
import sys
from A0012_direct_probe_counts import unaltered
from A0012_ordinary_species import inverse,unpack
from A0013_block_price import load,key
from A0013_angular_transfer import controls

def regular_hist(n):
    return [(h,c,n-h-c) for h in range(n+1) for c in range(n-h+1) if not (n-h-c)%2]
def main():
    st=perf_counter();controls()
    full=load('A0012-plane-action-dims')['by_histogram']
    cap={n:sum(v for k,v in full.items() if sum(map(int,k.split(',')))==n) for n in (2,3,4)}
    scalar=load('A0019-four-scalar-physical')['by_grade']
    cap.update({n:scalar[str(n)][0] for n in range(5,10)})
    S=sum(cap.values())+1
    raw=load('A0012-price');grp=load('A0012-grouped-price');pc=load('A0013-pole-price')['histogram']
    spec=load('A0012-ordinary-species')['census'];bare=unpack(inverse('HCS','P')[1][1])
    top=load('A0019-upper-pencil')['elementary_single_species_upper_bound']
    assert S==13543841251493 and top==25635456
    fulltypes=sum([regular_hist(n) for n in range(2,10)],[])
    scalars='scalar' in sys.argv[1:]
    alltypes=[t for t in fulltypes if not scalars or sum(t)<=4 or t[0]>=4]
    multiplier=2 if scalars else 1
    target=fulltypes+[(0,10,0),(1,9,0)]
    get=lambda t:unaltered(t,max(1,sum(t)-4),False) if sum(t)>=5 else {t:1}
    # The one coefficient direction or an earlier closed ambiguity can be
    # detected at a later field content. Charge the most expensive possible
    # row for each target, without assuming any starting histogram is preserved.
    placement={};upper={};units={};bounds={};words={}
    for x in target:
        k=key(x);n=sum(x);ev=str(max(4,n+n%2))
        lower=multiplier*S*max(o.get(x,0) for o in map(get,alltypes))
        upper[k]=sum(get(t).get(x,0) for t in ((0,10,0),(1,9,0)))*(top//2)
        placement[k]=lower+upper[k]
        lines=[0,0,0]
        for e,a,b in spec.get(k,[]):
            v=bare.get((*x,e),0) if e>3 else 0
            lines[0]+=a-12*v;lines[1]+=6*b-6*v;lines[2]+=3*v
        if k in pc:assert lines==pc[k]['per_read_word_counts']
        words[k]=lines
        units[k]=sum(r*v for r,v in zip(raw['rates_by_even_bin'][ev]+[grp['grouped_rate'][ev]],lines))
        if k in pc:bounds[k]=pc[k]['priced_rank']
    U=sum(upper[k]*units[k] for k in upper)
    per_row={key(t):sum(m*units[key(q)] for q,m in get(t).items() if key(q) in units) for t in alltypes}
    direct=U+multiplier*S*max(per_row.values())
    dimension=load('A0013-pole-dimensions_ambient')['rows']
    ordb={key((h,c,s)):bounds[key((h,c,s))]+(formal if h+c+s<5 and c else strength) for h,c,s,formal,strength in dimension}
    models={}
    for strategy,available in [('ordinary',ordb),('angular',bounds)]:
        for name,coef in [('supplied_duals',0),('one_prime',raw['fixed_prime_seconds_per_cubic_unit']),('rational_proxy',raw['exact_rational_seconds_per_cubic_unit'])]:
            choices={}
            for k,v in placement.items():
                r=available.get(k);choices[k]='direct' if r is None or v*units[k]<=r*units[k]+coef*r**3 else 'tomography'
            # Shared per-row cap, with interpolated histograms omitted before
            # taking the maximum over the possible lower product types.
            scans={key(t):sum(m*units[key(q)] for q,m in get(t).items()
                 if key(q) in choices and choices[key(q)]=='direct') for t in alltypes}
            top_cost=sum(v*units[k] for k,v in upper.items() if choices[k]=='direct')
            lower_cost=multiplier*S*max(scans.values())
            tom=sum(available[k]*units[k] for k in available if choices[k]=='tomography')
            interp=sum(coef*available[k]**3 for k in available if choices[k]=='tomography')
            cost=top_cost+lower_cost+tom+interp
            models[strategy+','+name]=dict(seconds=min(cost,direct),method_used='hybrid' if cost<direct else 'direct',
                hybrid_components=dict(top=top_cost,lower=lower_cost,quantum_interpolation_inputs=tom,interpolation=interp),
                largest_direct_lower_type=max(scans,key=scans.get),choices=choices)
    print(json.dumps(dict(lower_rows=S,elementary_lower=multiplier*S,elementary_upper=top,total=multiplier*S+top,lower_dictionary="four fixed normal gravitons, two-plane difference" if scalars else "single transverse weight minus two",largest_lower_graph_histogram=key(max(alltypes,key=lambda x:per_row[key(x)])),closed_contact_caps=cap,
        per_product_price=per_row,per_local_vertex_price=units,upper_by_inserted_vertex=upper,
        upper_direct=U,direct_graph_seconds=direct,worst_direct_lower=max(per_row,key=per_row.get),
        lower_one_prime_dense_proxy=raw['fixed_prime_seconds_per_cubic_unit']*S**3,
        lower_rational_dense_proxy=raw['exact_rational_seconds_per_cubic_unit']*S**3,
        eight_byte_square=8*S*S,models=models,seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()
