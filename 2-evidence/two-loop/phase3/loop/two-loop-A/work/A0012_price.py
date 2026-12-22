"""Cost of the guaranteed adjoint with direct ordinary readings and an
alternative plane-action interpolation. All inventories are integers; rates
are recorded single-worker benchmarks and transfers, never lower bounds on
a possible sparse or symmetry-reduced detector.
"""
from A0012_direct_probe_counts import rtypes,partitions_by_type,currents,S
from pathlib import Path
from collections import Counter
from functools import cache
from itertools import product
from math import comb,prod,factorial,log2,ceil
import json
r=Path(__file__).parent
def read(k):return json.loads((r/('A0012-'+k+'.json')).read_bytes())
def n(v):return sum(map(int,v.split(',')))
@cache
def primary_work(z,cap,g,rigid):
    ans=0
    for u in product(*(range(i+1) for i in z)):
        if u==z:continue
        mult=prod(comb(i,j) for i,j in zip(z,u))
        if not any(u):ans+=mult*len(rtypes((),g,rigid));continue
        for part,m in partitions_by_type(u,cap).items():
            ans+=mult*m*sum(len(rtypes(a,g,rigid)) for a in product(*(currents(v)[0] for v in part)))
    return ans
def benchmark():
    rates={}
    for k in (4,6,8):
        v=read('lower-periods-'+str(k))['families'];rates[k]=[v[f]['seconds'] for f in ('physical','FP')]
    rates[10]=[]
    for family in ('cs','fp'):
        v=read(f'multiray-{family}-6');rates[10].append(sum(x for k,x in v.items() if k.endswith('_seconds')))
    return rates
def inventory(probes,rates):
    census=read('ordinary-species')['census'];routes=read('ordinary-routes')['routes'];by={};geom=[0]*4;num=[0,0];clock=[0.,0.]
    for key,m in probes.items():
        val=n(key);b=4 if val<=4 else 6 if val<=6 else 8 if val<=8 else 10
        for e,p,f in census.get(key,[]):
            z=by.setdefault((val,e),[0,0]);z[0]+=m*p;z[1]+=6*m*f
            num[0]+=m*p;num[1]+=6*m*f;clock[0]+=m*p*rates[b][0];clock[1]+=6*m*f*rates[b][1]
        for e,*v in routes.get(key,[]):
            for j,x in enumerate(v):geom[j]+=m*x
    return dict(probes=sum(probes.values()),number=num,seconds=clock,route_occurrences=geom,
       by_valence_and_edges={f'{a},{b}':v for (a,b),v in sorted(by.items())})
def raw_invariants(h,c,s,d,ghost=0,extra_spin=0,independent=1):
    # Fixed spin pairings span by Clifford completeness; symmetric external
    # labelling is applied inside the evaluation of each raw spanning tensor.
    np=(s+extra_spin)//2;assert not (s+extra_spin)%2
    base=2*h+3*c+s+d+ghost
    dfs=lambda k:prod(range(k,0,-2))
    z=0
    for ranks in product(range(6),repeat=np):
        v=base+sum(ranks)
        if not v%2:z+=dfs(v-1)
        if v>=11 and (v-11)%2==0:z+=comb(v,11)*dfs(v-12)
    return z*independent**d
def main():
    cut=read('direct-probe-counts');ambient=read('ambient-action-blocks')['by_histogram'];plane=read('plane-action-dims')['by_histogram']
    obs=read('lower-chart-dimensions')['rows'];ranklo=11006088128519218140;rankhi=sum(ambient.values())+1
    assert rankhi==11006707664537367033
    rates=benchmark();data={k:inventory(pr,rates) for k,pr in [('direct',cut['lower_queries']),('upper_lower',cut['upper_subleading_queries']),('tomography',plane)]}
    signed=read('signed-cs-word-0');fp=read('actual-fp-period');boost=read('top-boost-routes')['counts'];top={}
    for tag,e in product('CH',(12,13)):
        pr=boost[f'{tag},{e},physical'][0];ff=6*boost[f'{tag},{e},FP'][0]
        # For the H label both assignments of the charged momentum may
        # require separate reductions, even after the 1848 wave sum.
        distinct=1+int(tag=='H')
        secs=[pr*(signed['polynomial_and_direct_sew_seconds']+distinct*signed['period_seconds']),
              ff*(signed['polynomial_and_direct_sew_seconds']+distinct*fp['shared_period_seconds'])]
        top[f'{tag},{e}']=dict(numbers=[pr,ff],seconds=secs,screened_denominators=read(f'screened-denominators-{tag}-{e}')['counts']['actual'])
    mix=read('mixed-response')['stats'];troot=sum(x['seconds'] for x in mix)/sum(sum(x['updates'].values()) for x in mix)
    inv=read('invariant-bench')['median_seconds'];linear=read('dense-calibration-bench');op=linear['modular'][-1]['solve']/1024**3
    rat=linear['rational'][-1]['solve']/128**3
    tre=cut['rooted_lower_operations'];rootops=sum(v for k,v in tre.items() if not k.startswith('inverse') and k!='local placements')
    changes=sum(m*primary_work((h,c,s),7 if n==9 else n,g,n==9) for n,h,c,s,g,m in obs if m)
    probes=cut['lower_rows'];tq=Counter(cut['lower_queries']);tq.update(cut['upper_subleading_queries'])
    action_evals=sum(m*ambient.get(k,0) for k,m in tq.items());classical_rows=tre['local placements']+sum(read('upper-payload-231')['local_read_placements'].values())
    # Conservative price for certification of primary interpolation probes:
    # do not exploit the further C/G split inside each (fields,ghost) block.
    site_cubes=sum(row[-1]**3 for row in obs);site_squares=sum(row[-1]**2 for row in obs)
    fullcubes=sum(m**3 for m in plane.values());fullsq=sum(m*m for m in plane.values())
    dims=sum(m for m in plane.values());high=max(plane.values())
    classical=read('upper-payload-231')['seconds'];mom=read('full-moment-table')['seconds']
    base=dict(classical_upper=classical,all_Wick_moments=mom,lower_tree_source_and_inverse=rootops*troot,
       lower_primary_variations=changes*troot,upper_subleading_primary_assembly=cut['upper_subleading_queries_count']*troot,
       classical_and_boundary_observation_assembly=(action_evals+classical_rows)*inv,
       selected_probe_certificate_entries=site_squares*inv,
       screened_top_quantum=sum(sum(v['seconds']) for v in top.values()),pole_lift=0)
    tables={}
    for flavor,numerate in [('direct','direct'),('tomography','tomography')]:
        z=dict(base);z['lower_quantum']=sum(data[numerate]['seconds'])
        if flavor=='direct':z['upper_subleading_quantum']=sum(data['upper_lower']['seconds'])
        else:
            z['plane_interpolation_entries']=fullsq*inv
            z['contract_reconstructed_plane_action']=sum(m*plane.get(k,0) for k,m in tq.items())*inv
        ops=site_cubes+probes*rankhi**2+(fullcubes if flavor=='tomography' else 0)
        for alg,rate in [('one_prime',op),('exact_rational_cubic_proxy',rat)]:
            q=dict(z);q['dense_linear_algebra']=ops*rate;total=sum(q.values())
            tables[flavor+','+alg]={'seconds':q,'total_worker_seconds':total,'ideal_1000_seconds':total/1000}
    rawA={k:raw_invariants(*map(int,k.split(',')),20-int(k.split(',')[2])//2,independent=n(k)-1) for k in ambient}
    # Worst column scan in a cold literal spanning presentation. No rank
    # search cost is charged twice to the ready-basis case.
    cold={}
    for nlegs,h,c,s,g,m in obs:
        if not m:continue
        d=(41-s)//2 if g=='spin' else (42-s)//2;ex=int(g=='spin');gv={'spin':0,'vector':1,'form':2}[g]
        count=raw_invariants(h,c,s,d,gv,ex,nlegs-int(nlegs==9))
        # Assign each ordinary leg to the curvature/gauge filtration by
        # a labelled subset. 4 factors per leg bound the expansion of a
        # linearized curvature or a free gauge input in that slot.
        cold[nlegs,h,c,s,g]=count*(8**nlegs)
    site_scan=sum(m*cold[nlegs,h,c,s,g] for nlegs,h,c,s,g,m in obs if m)
    site_elim=sum(m*m*cold[nlegs,h,c,s,g] for nlegs,h,c,s,g,m in obs if m)
    raw_action_evals=sum(m*rawA.get(k,0) for k,m in tq.items())
    raw_elim=probes*rankhi*sum(rawA.values())
    fallback=read('detector-grid')['full_probes']
    print(json.dumps(dict(rates_by_even_bin=rates,inventory=data,top=top,lower_tree_source_ops=rootops,lower_primary_ops=changes,
        measured_tree_seconds_per_update=troot,basis_evaluation_seconds=inv,action_coefficient_evaluations=action_evals,
        reference_classical_cochain_placements=classical_rows,ambient_rank=[ranklo,rankhi],retained_lower_design=probes,
        fixed_prime_seconds_per_cubic_unit=op,exact_rational_seconds_per_cubic_unit=rat,
        plane_basis_dimension=dims,largest_plane_block=high,selected_probe_certificate_square=site_squares,
        selected_probe_certificate_cubic_envelope=site_cubes,plane_square=fullsq,plane_cubic=fullcubes,
        min_square_bytes_modular=8*ranklo**2,dense_rectangular_bytes=8*rankhi*probes,largest_plane_square_bytes=8*high**2,
        tables=tables,cold_naive_template_scan=dict(ambient_templates=sum(rawA.values()),calibration_basis_evaluations=raw_action_evals,
        calibration_pivot_units=raw_elim,design_basis_evaluations=site_scan,design_pivot_units=site_elim,
        extra_single_prime_and_entry_proxy_seconds=(raw_action_evals+site_scan)*inv+(raw_elim+site_elim)*op,
        exhaustive_candidate_rows_if_needed=fallback),
        caveat='exact structural inventories, dense reference scenarios only. By-valence times transfer complete projective CS and FP words to other species and edge counts. The spin-rich rank-eight numerator benchmark omits integration. Half-valued fields, severe coefficient growth, actual sparse support, cache effects, cluster communication and Krylov/Clebsch optimizations can change these times. Cubic unit rates are extrapolations, not complexity theorems or achievable cluster runtimes.'),indent=2))
if __name__=='__main__':main()
