"""Sequential exact-output replay and streaming SHA-256 verification of the A21 certificates."""
from pathlib import Path
from subprocess import run
from time import perf_counter
from fractions import Fraction as Q
import json,os,sys
from A0019_verify import CHILD,digest,switches
WORK=Path(__file__).resolve().parent
TRACK=WORK.parent
def data(name):return json.loads((WORK/('A0021-'+name+'.json')).read_bytes())
GRAPH=[('orbits','','orbits'),('reprice','orbits','price-orbits'),('neutral','','neutral'),('upper_screen','','upper-screen'),
       ('pooled_period','4 6 8 10','pooled-period'),('portfolio','screen','price-screen'),('portfolio','pooled-single','price-pooled-single'),
       ('portfolio','pooled','price-pooled'),('ranktwo','','ranktwo'),('ranktwo_price','','ranktwo-price'),('shared_moments','','shared-moments')]
FIBRE=[('packet',f'{n} {j}',f'packet-{n}') for n,j in ((0,0),(164,5),(91,11))]
FIBRE += [('packet','0 0 short','packet-0-short'),('pauli_volume','','pauli-volume'),('spin_paths','','spin-paths'),('spin_paths','8','spin-paths-rank8'),
          ('spin_pairpaths','8','spin-pairpaths'),('metric_packet','','metric-packet'),('einstein_packet','','einstein-packet'),
          ('fermion_packet','','fermion-packet'),('spin_paths','8 factors','spin-factors'),
          ('spin_pairpaths','8 factors','spin-pair-factors'),('spin_bank','','spin-bank')]
FLOW=[('lower_flow','','lower-flow-5-0-4'),('lower_flow','tight','lower-flow-tight'),
      ('lower_flow','4-1-4 tight','lower-flow-4-1-4'),('lower_flow','7-0-2 tight','lower-flow-7-0-2'),
      ('lower_flow','6-1-2 tight','lower-flow-6-1-2')]
RANK=[('ranktwo_price','flow','ranktwo-flow'),('ranktwo_price','word','ranktwo-word'),('lowrank','','lowrank'),('rank4_period','','rank4-period'),
      ('rank4_period','5','rank5-period'),('rank4_price','','rank4-price'),('rankfive','','rankfive'),('pole_upper','','pole-upper'),('pole_upper','short','pole-upper-short'),('pole_many','','pole-many')]
FINAL=[('final_price',k,'final-price'+('' if k=='final' else '-'+k.replace('_','-'))) for k in ('final','no_medium','no_poles','unshared')]
EXTRA=[('rankseven','','rankseven'),('normal_recoil','','normal-recoil'),('compact_sites','','compact-sites'),
       ('closed_sew','','closed-sew'),('principal_upper','','principal-upper'),('final_price','seven','seven-price'),
       ('final_price','small_sites','compact-price'),('final_price','principal','principal-price'),('final_price','principal_unshared','principal-price-unshared')]
MIXED=[('mixed_vacua','','mixed-vacua'),('mixed_trees','','mixed-trees'),('final_price','mixed','mixed-price'),
       ('mixed_screen','0 12','mixed-screen'),('final_price','mixed_flow','mixed-price-flow')]
MERGERS=[('merge_screen','0 20','merger-screen'),('final_price','metric_mergers','metric-merger-price'),('final_price','mixed_mergers','mixed-merger-price')]
TANGENT=[('tangent_trees','','tangent-trees'),('final_price','metric_tangent','metric-tangent-price'),('final_price','mixed_tangent','mixed-tangent-price')]
SUPPLEMENT=[('tangent_trees','bosons','tangent-bosons'),('outer_supplement','','outer-supplement'),('final_price','mixed_complete','complete-price')]
SETS=dict(graph=GRAPH,fibre=FIBRE,flow=FLOW,rank=RANK,final=FINAL,extra=EXTRA,mixed=MIXED,mergers=MERGERS,tangent=TANGENT,supplement=SUPPLEMENT)
PRICED={'orbits','reprice','portfolio','ranktwo_price','rank4_price','final_price'}
def clean(d,timing,level=0):
    if isinstance(d,list):return [clean(v,timing,level+1) for v in d]
    if not isinstance(d,dict):return d
    return {k:clean(v,timing,level+1) for k,v in d.items() if not ((k=='seconds' and (not level or timing)) or (timing and k.endswith('_seconds')))}
def replay(items):
    st=perf_counter();refs=set();cpus={}
    env=dict(os.environ,PYTHONDONTWRITEBYTECODE='1',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
    for name,argv,receipt in items:
        switches()
        cmd=[sys.executable,'-X','utf8','-B','-c',CHILD,str(WORK),'A0021_'+name+'.py',*argv.split()]
        r=run(cmd,cwd=TRACK,env=env,capture_output=True)
        if r.returncode:raise RuntimeError(receipt+' '+r.stderr.decode('utf-8',errors='replace'))
        v=json.loads(r.stdout);a,b=[clean(t,name not in PRICED) for t in (v['answer'],data(receipt))]
        assert a==b,(receipt,[k for k in a.keys()|b.keys() if a.get(k)!=b.get(k)])
        refs.update(v['inputs']);cpus[receipt]=v['cpu']
    return dict(outputs=list(cpus),project_inputs=sorted(refs),child_cpu_seconds=cpus,
        total_child_cpu_seconds=round(sum(cpus.values()),3),wall_seconds=perf_counter()-st)
BASE=['../PROTOCOL.md','inbox/INSTR-A-0021.md','outbox/REPORT-A-0004.md','outbox/REPORT-A-0012.md','outbox/REPORT-A-0013.md',
      'outbox/REPORT-A-0019.md','outbox/REPORT-A-0020.md','outbox/NOTE-A-0019-14.md','outbox/NOTE-A-0020-12.md',
      '../two-loop-B/outbox/REPORT-B-0010.md','../two-loop-B/outbox/REPORT-B-0018.md','../two-loop-B/outbox/NOTE-B-0009-34.md',
      '../two-loop-B/outbox/NOTE-B-0010-13.md','../two-loop-B/outbox/NOTE-B-0010-16.md','work/A0020-manifest.json','work/A0020-verification.json',
      'work/A0013-final-manifest.json','work/A0019-graph-adjoint.json' if (WORK/'A0019-graph-adjoint.json').exists() else 'work/A0012-graph-adjoint.json',
      '../../work/two-loop-strategy/TWO-LOOP-PROOFS.md','../../work/audit-paper3-g1/AUDIT-paper3-g1.md']
def manifest():
    refs=set(BASE)
    refs.update('../two-loop-B/outbox/NOTE-B-0019-'+str(i)+'.md' for i in range(1,6))
    refs.update(['../two-loop-B/work/B19-sites.json','../two-loop-B/work/B19-pauli-sunset.json','../two-loop-B/work/B19-form-vacua.json',
                 'work/A0020Weights.exe','work/A0020Weights.cs','work/A0021WeylTrees.exe','work/A0021WeylTrees.cs','outbox/NOTE-A-0019-15.md'])
    for tag in SETS:refs.update(data('replay-'+tag)['project_inputs'])
    refs.update('outbox/'+p.name for p in (TRACK/'outbox').glob('NOTE-A-0021-*.md'))
    for pat in ('A0021_*.py','A0021-*.json'):
        refs.update('work/'+p.name for p in WORK.glob(pat) if p.name not in ('A0021-manifest.json','A0021-verification.json'))
    return {k:digest(TRACK/k) for k in sorted(refs)}
def check():
    f=manifest();assert f==data('manifest')
    num=0;cpu=0
    for s,seq in SETS.items():
        z=data('replay-'+s);assert z['outputs']==[q[2] for q in seq];num+=len(seq);cpu+=z['total_child_cpu_seconds']
    l4=data('lowrank');l5=data('rankfive');p=data('pole-upper');final=data('final-price')
    assert l4['total']==l5['total']==final['total']==3432993
    assert l4['upper_on_rows_with_rank_above_four']==607894 and l5['upper_on_rank_above_five']==281518
    assert sum(final['nested_budgets'])==3432993 and final['original_one_merger_evaluations']==8*final['actual_one_merger_evaluations']
    assert [l5['by_arity'][str(n)]['five_plane_sites'] for n in (6,7,8,9)]==[1,14,58,230]
    assert p['leading_original']==data('ranktwo')['reconstructed']=='3/1408'
    assert p['monomial_tests']==112 and p['all_regular_one_charge_tests']==6096
    assert p['regular_mixed_grade_minus_two_tests']==576 and p['distinct_poles']==3
    assert len(p['actual_nine_field_controls'])>=3 and all(Q(x['direct'])==Q(x['three_evaluations'])!=0 for x in p['actual_nine_field_controls'])
    assert data('ranktwo-price')['upper_tree_placements']==519184512
    assert data('pauli-volume')['ordered_endpoint_pairs']==96 and data('pauli-volume')['primitive_bubble_factor']=='-1/23956349788800'
    assert sum(data('spin-paths-rank8')['terms'].values())==960 and data('spin-pairpaths')['total_number_of_ordered_placements']==1944
    assert data('spin-bank')['physical_cartesian_products']==56**4 and data('spin-bank')['independent_basis_tuple_checks']==12
    assert data('fermion-packet')['sectors']['Rarita']['full_reversed_entries_checked']==352**2
    assert data('einstein-packet')['Liedensity_Ward_entire_symmetric_tensors']==176
    assert data('shared-moments')['geometries_by_valence'][9]==70438362
    for row in (0,164,91):assert data('packet-'+str(row))['independent_full_tensor_checks']==360
    arch=final
    one=data('principal-upper');rk=data('rankseven');compact=data('compact-sites');mixed=data('mixed-vacua')
    assert rk['combined_cap_above_4_5_6_7']==[607894,279279,4483,0]
    assert rk['rank_4_to_7_budgets']==[2825099,328615,274796,4483]
    assert compact['sites_rank_4_to_7_by_arity']['9']==[7977,120,40,3]
    assert one['regular_chart_pairs']==43 and one['proper_one_charge_mass_tests']==21844
    assert one['complete_mixed_grade_minus_two_tests']==2064 and one['per_class_rational_moment_tests']==6510
    assert one['leading_original']=='3/1408' and len(one['actual_nine_field_controls'])==3
    assert data('normal-recoil')['all_subset_mass_checks']==5388 and data('spin-bank')['complete_dense_dual_reverse_contractions']==3
    sewn=data('closed-sew');assert sewn['summed_oriented_routings']==1464 and Q(sewn['exact_stripped_integrand'])==Q(sewn['reverse_full_contraction'])!=0
    assert mixed['recipes']['two_metric_two_form']['witness'][1]=='-6603200600865230808829707700214091193358745600000000000'
    assert data('mixed-trees')['number_patterns']==350
    extra=data('tangent-trees');assert extra['literal_subset_replays']>=5 and extra['first_weight_rows']>=50
    assert len(data('outer-supplement')['rows'])==4 and data('tangent-bosons')['first_weight_rows']==2
    choices=[('four fixed gravitons',data('metric-tangent-price')),('two gravitons and two three-forms',data('complete-price'))]
    dictionary,final=min(choices,key=lambda p:p[1]['models']['angular,supplied_duals']['seconds'])
    assert final['raw_upper_evaluations']==291115440 and final['actual_one_merger_evaluations']==206976
    report=final['models']['angular,supplied_duals'];assert 1e9<report['seconds']<data('rank4-price')['models']['angular,supplied_duals']['seconds']
    assert abs(report['seconds']-sum(v['numerator_or_direct'] for v in report['lower'].values())-sum(report['shared_periods'])-report['upper_direct']-report['tomography'])<16
    return dict(pinned_files=len(f),replayed_outputs=num,child_cpu_seconds=round(cpu,3),graph_forecast=report['seconds'],cheapest_checked_lower_dictionary=dictionary,
        support_ceiling=final['total'],upper_mixed_graph_evaluations=final['raw_upper_evaluations'],normalized_control='3/1408',
        matched_anomaly_value=None,manifest_sha256=digest(WORK/'A0021-manifest.json'))
if __name__=='__main__':
    switches();s=sys.argv[1] if len(sys.argv)>1 else 'check'
    z=replay(SETS[s]) if s in SETS else manifest() if s=='manifest' else check() if s=='check' else None
    if z is None:raise SystemExit('choose a replay group, manifest or check')
    print(json.dumps(z,indent=2))

