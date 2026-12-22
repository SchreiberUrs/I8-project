"""Certified per-histogram upper bounds for a calibrated detector's quantum
placements and separate cost models for the original and reordered adjoints.
"""
from collections import Counter,defaultdict
from pathlib import Path
from time import perf_counter
from A0012_direct_probe_counts import read
from A0013_angular_transfer import controls
import json
ROOT=Path(__file__).resolve().parent
def load(s):return json.loads((ROOT/(s+'.json')).read_bytes())
def key(x):return ','.join(map(str,x))
def expensive(cap,types,target):
    # A selected homogeneous row has one of these known types. Bound each
    # requested ordinary histogram separately, with the actual capacities.
    used=total=0
    for score,available in sorted(((d.get(target,0),m) for m,d in types),reverse=True):
        if used==cap or not score:break
        take=min(cap-used,available);total+=take*score;used+=take
    return total

def main():
    controls();start=perf_counter()
    partial=load('A0013-form-ward-counts');wfull=load('A0013-ward-blocks')
    ward={tuple(r[:3]):r[3] for r in wfull['rows']}
    a={tuple(r[1:4]):r[-1] for r in partial['rows'] if r[4]=='action'}
    W=load('A0012-physical-spin11')['physical_Ward_action_by_valence']
    all_rows=partial['rows']+[r for r in load('A0012-lower-chart-dimensions')['rows'] if r[0]==9]
    groups=defaultdict(list);by_k=defaultdict(list);rigid=[];early=[]
    rank={};partial_by={};physical_by={};basis_bound={}
    for n,h,c,s,g,m in all_rows:
        if not m or g=='action':continue
        if n==9:
            assert g=='spin';rigid.append((m,read((h,c,s),7,g,True)));continue
        d=read((h,c,s),n,g,False);q=(m,d)
        if n<3:early.append(q);continue
        x=(h+(g=='vector'),c,s+(g=='spin'));assert sum(x)==n+1
        assert [(t,v) for t,v in d.items() if sum(t)==n+1]==[(x,1)]
        groups[x].append(q);by_k[n+1].append(q)
    u=11+737+1
    for k in range(4,10):
        basis_bound[k]=u
        partial_by[k]=sum(v for x,v in a.items() if sum(x)==k)
        physical_by[k]=sum(v for x,v in ward.items() if sum(x)==k)
        assert physical_by[k]==W[k]
        for x,v in a.items():
            if sum(x)==k:
                r=v-ward[x];rank[x]=r
                assert 0<=r<=sum(m for m,d in groups[x])
        u+=W[k]
    assert u==619536018148893
    fixed=load('A0013-lower-price');pp=load('A0013-pole-price')
    prices=load('A0012-price');gr=load('A0012-grouped-price')
    U=load('A0012-direct-probe-counts')['upper_subleading_queries']
    ambient=load('A0013-pole-dimensions_ambient')['rows']
    new={};old={};unproj={};pole={};unit={};bins={};weights={}
    original_per=Counter()
    for xdict in [early,rigid]+list(by_k.values()):
        for m,d in xdict:
            for x,v in d.items():original_per[x]+=m*v
    assert {key(x):v for x,v in original_per.items()}==fixed['placements_by_histogram']
    full_by_number={k:sum(sum(m for m,d in types) for x,types in groups.items() if sum(x)==k) for k in range(4,10)}
    for h,c,s,f,explicit in ambient:
        x=(h,c,s);n=sum(x);name=key(x);bins[name]=n
        raw_placements=sum(m*d.get(x,0) for m,d in early)
        for y,types in groups.items():raw_placements+=expensive(rank[y],types,x)
        for k,types in by_k.items():raw_placements+=expensive(basis_bound[k],types,x)
        raw_placements+=expensive(u,rigid,x)
        raw_placements=min(raw_placements,original_per[x])
        new[name]=raw_placements+U.get(name,0);old[name]=original_per[x]+U.get(name,0)
        v=pp['histogram'][name];pole[name]=v['priced_rank']
        unproj[name]=pole[name]+(f if n<5 and c else explicit)
        even=str(max(4,n+n%2));rates=prices['rates_by_even_bin'][even]+[gr['grouped_rate'][even]]
        weights[name]=v['per_read_word_counts'];unit[name]=sum(p*t for p,t in zip(weights[name],rates))
    scores={};models={}
    for design,direct in [('fixed_A12',old),('graded_Ward',new)]:
        full=sum(v*unit[x] for x,v in direct.items());scores[design+'_direct']=full
        for mode,rows in [('ordinary',unproj),('B9.3',pole)]:
            for label,coef in [('given_duals',0),('one_prime',prices['fixed_prime_seconds_per_cubic_unit']),('rational_proxy',prices['exact_rational_seconds_per_cubic_unit'])]:
                nrows=Counter();by=Counter();words=Counter();cost=0;interp=0;dec={};sq=cu=0
                for x,D in direct.items():
                    v=rows[x];use=(v*unit[x]+coef*v**3<D*unit[x])
                    num=v if use else D;cut=mode if use else 'direct';val=num*unit[x]
                    nrows[cut]+=num;by[bins[x]]+=val;cost+=val
                    for i,w in enumerate(weights[x]):words[i]+=num*w
                    dec[x]=[cut,num]
                    if use:sq+=v*v;cu+=v**3
                interp=coef*cu
                models[design+','+mode+','+label]=dict(quantum_seconds=cost,interpolation_proxy_seconds=interp,
                    sum_seconds=cost+interp,quantum_by_valence=by,placements=nrows,word_counts=words,
                    chosen=dec,dense_square_entries_if_interpolating=sq,dense_cubic_units_if_interpolating=cu)
    # Reference for a graded dense calibration after the zero-cost Ward
    # kernel, adapted bases and their lifts have been supplied. Early rows
    # can use an undivided lower block. In arity nine local rows see only
    # their own nine-field histogram and the residual lower columns.
    mE=sum(m for m,d in early)+sum(m for k in range(4,9) for m,d in by_k[k])
    pE=11+737+1+sum(partial_by[k] for k in range(4,9));u8=basis_bound[9]
    mR=sum(m for m,d in rigid);ninth=partial_by[9];e=prices['basis_evaluation_seconds']
    # Charge a full dense basis-change on the rigid scans (also covers
    # multiplying the row by the surviving basis for W9 and lower lifts).
    cubic=dict(early=mE*pE**2,ninth_local=sum(sum(m for m,d in vs)*(a[x]+u8)**2 for x,vs in groups.items() if sum(x)==9),
        local_residual=full_by_number[9]*u8**2,rigid_conversion=mR*(ninth+u8)*u,rigid_elimination=mR*u**2,
        early_backsolve=pE**3,ninth_backsolves=sum(a[x]**3 for x in groups if sum(x)==9),rigid_backsolve=u**3)
    entries=mE*pE+sum(sum(m for m,d in vs)*(a[x]+u8) for x,vs in groups.items() if sum(x)==9)+mR*(ninth+u8)
    tagged=dict(units=cubic,one_prime_seconds=sum(cubic.values())*prices['fixed_prime_seconds_per_cubic_unit'],
        rational_proxy_seconds=sum(cubic.values())*prices['exact_rational_seconds_per_cubic_unit'],
        coefficient_assembly_entries=entries,assembly_proxy_seconds=entries*e,
        biggest_pure_ninth_local_rank=max(rank.values()),eight_bytes_square_on_largest_local_rank=8*max(rank.values())**2)
    n9upper={k:v for k,v in U.items() if bins.get(k)==9}
    print(json.dumps(dict(graded_action_rows={key(x):r for x,r in rank.items()},residual_lower_plus_reference=basis_bound,
        maximum_final_rigid_rows=u,early_unchanged_rows=sum(m for m,d in early),
        support=min(sum(rank.values())+sum(basis_bound.values())+u+sum(m for m,d in early),fixed['rank_interval'][1]),
        support_rules='At k>=4 choose local rows on pure strict k-actions within their individual free-gauge histograms, then extend on the lower residual. Include all exact-cost-zero form tests. Thin redundant columns on the final quotient. Each graded group bound remains valid.',
        old_direct_placements=old,graded_direct_placement_ceiling=new,models=models,direct_seconds=scores,
        ninth_upper_sublower=n9upper,graded_dense_reference=tagged,
        old_common_one_prime_reference=fixed['one_prime_dense_cubic_seconds'],
        common_ten_field_graph_seconds=load('A0013-upper-prune')['total_upper_worker_seconds'],
        earlier_note4_top_seconds=fixed['retained_upper_price'],seconds=perf_counter()-start),indent=2))
if __name__=='__main__':main()
