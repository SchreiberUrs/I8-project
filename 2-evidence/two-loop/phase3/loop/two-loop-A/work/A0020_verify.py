"""Authenticate and replay track A20. Each replay lane is single-threaded."""
from hashlib import sha256
from pathlib import Path
from subprocess import run
from time import perf_counter
import json,os,sys
from A0019_verify import CHILD,digest,switches
WORK=Path(__file__).resolve().parent
TRACK=WORK.parent

def data(x):return json.loads((WORK/('A0020-'+x+'.json')).read_bytes())
def clean(x,level=0):
    if isinstance(x,list):return [clean(a,level+1) for a in x]
    if not isinstance(x,dict):return x
    out={}
    for k,v in x.items():
        if k=='seconds' and level==0:continue
        if k=='primes_seconds':out[k]=[y[0] for y in v]
        else:out[k]=clean(v,level+1)
    return out
EXPLORATION=[('flag_counts',f'{m} {v} {k}',f'flag-{m}-{v}-{k}') for m in range(4,9) for v in ('body','ideal') for k in ('00','01','10','11')]
BASIS=[
    ('tangent_fock','','tangent-fock'),('tangent_fock','6','tangent-fock-6'),('tangent_fock','7','tangent-fock-7'),
    ('metric_vacuum','1009','metric-vacuum-1009'),('metric_vacuum','65537','metric-vacuum-65537'),
    ('metric_vacuum','1009 6','metric-span-6'),('metric_vacuum','1009 7','metric-span-7'),
    ('vector_vacuum','symmetric','vector-symmetric')]
for k in ('00','01','10','11'):BASIS.append(('eight_counts',k,'eight-'+k))
DIMS=[('soft_hard_counts',k,'soft-hard-'+k) for k in ('connected','twist')]
DIMS += [('even_soft',str(i),'even-soft-'+str(i)) for i in (0,1)]
DIMS += [('rank_kernel',str(i),'rank-kernel-'+str(i)) for i in (0,1)]
DIMS += [('fourdim',k,'fourdim'+('-rank-'+k if k else '')) for k in ('','1','2')]
DIMS += [('gale_terms','all','gale-shapes'),('gale_chars','','gale-characters'),('spin_factors','','spin-factors'),
         ('angular_factors','','angular-factors'),('gale_price_rank','','gale-rank'),('gale_price_rank','angular','angular-gale-rank')]
GRAPH=[('cayley','','cayley'),('cayley_tensor','','cayley-tensor'),('low_euler','','low-euler'),
       ('neutral_recoil','','neutral-recoil'),('neutral_price','','neutral-price'),('laurent_upper','','laurent-upper'),
       ('weighted_trees','','weighted-trees')]
GRAPH += [('price',m,'price-'+f) for m,f in [('raw4','raw4'),('stationary','stationary'),('gale','gale'),
           ('gale31','gale31'),('gale_ct','gale-ct'),('gale_ct_weight','ct-weight')]]
def replay(items):
    refs=set();times={};st=perf_counter()
    env=dict(os.environ,PYTHONDONTWRITEBYTECODE='1',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
    for name,arg,expect in items:
        switches()
        cmd=[sys.executable,'-X','utf8','-B','-c',CHILD,str(WORK),'A0020_'+name+'.py',*arg.split()]
        r=run(cmd,cwd=TRACK,env=env,capture_output=True)
        if r.returncode:raise RuntimeError(expect+': '+r.stderr.decode(errors='replace'))
        v=json.loads(r.stdout)
        a,b=clean(v['answer']),clean(data(expect))
        assert a==b,(expect,[k for k in set(a)|set(b) if a.get(k)!=b.get(k)])
        refs.update(v['inputs']);times[expect]=v['cpu']
    return dict(outputs=list(times),project_inputs=sorted(refs),cpu=times,total_cpu=round(sum(times.values()),3),wall_seconds=perf_counter()-st)
BASE=['../PROTOCOL.md','inbox/INSTR-A-0020.md','outbox/REPORT-A-0019.md','outbox/REPORT-A-0012.md','outbox/REPORT-A-0004.md',
      'outbox/NOTE-A-0013-11.md','outbox/NOTE-A-0019-5.md','outbox/NOTE-A-0019-11.md','outbox/NOTE-A-0019-15.md',
      '../two-loop-B/outbox/REPORT-B-0004.md','../two-loop-B/outbox/REPORT-B-0011.md',
      '../two-loop-B/outbox/NOTE-B-0009-32.md','../two-loop-B/outbox/NOTE-B-0009-34.md','../two-loop-B/outbox/NOTE-B-0010-8.md',
      '../../work/two-loop-strategy/TWO-LOOP-PROOFS.md','../../work/audit-paper3-g1/AUDIT-paper3-g1.md',
      'work/A0019-manifest.json','work/A0019-verification.json','work/A0015-ward-line.json','work/A0019-euler-benchmark.json']
FINAL=[('parity','','parity'),('label_parity','','label-parity'),('defect_terms','','defect-shapes'),
       ('gale_chars','defect','defect-characters'),('closed_caps','','closed-caps'),
       ('singular_euler','','singular-euler'),('independent','','independent')]
for m in ('final31_weight','final_weight','final_ct_weight','final_ct'):
    FINAL.append(('price',m,'price-'+m.replace('_','-')))
BASE+=['../two-loop-B/outbox/REPORT-B-0015.md','../two-loop-B/outbox/REPORT-B-0017.md','../two-loop-B/outbox/REPORT-B-0010.md',
       '../two-loop-B/work/B15-scopes.json','work/A0019-symmetric-price.json','work/A0012-graph-adjoint.json']
SETS={'exploration':EXPLORATION,'basis':BASIS,'dims':DIMS,'graph':GRAPH,'final':FINAL}
def manifest():
    refs=set(BASE)
    for tag in SETS:refs.update(data('replay-'+tag)['project_inputs'])
    refs.update('outbox/'+p.name for p in (TRACK/'outbox').glob('NOTE-A-0020-*.md'))
    for pat in ('A0020_*.py','A0020*.cs','A0020-*.txt','A0020-*.json'):
        refs.update('work/'+p.name for p in WORK.glob(pat) if p.name not in ('A0020-manifest.json','A0020-verification.json'))
    return {s:digest(TRACK/s) for s in sorted(refs)}
def check():
    f=manifest();assert f==data('manifest')
    allout=[];cpu=0
    for tag,items in SETS.items():
        q=data('replay-'+tag);assert q['outputs']==[t[-1] for t in items];allout+=q['outputs'];cpu+=q['total_cpu']
    a=data('gale-rank');cost=data('price-final-ct-weight')
    assert a['by_grade']['4']==2 and sum(cost['closed_caps'].values())+1==cost['lower']
    assert cost['eight_byte_square']==8*cost['lower']**2
    assert data('cayley')['channel_tests']==12*31*501 and data('neutral-recoil')['all_channel_units']==12*33*501
    assert data('cayley-tensor')['rational_target']==data('neutral-recoil')['rational_target']=='3/1408'
    assert data('low-euler')['total']==583 and data('laurent-upper')['largest_mixed_order']==4
    assert data('metric-vacuum-1009')['dimension']==65536
    final=data('closed-caps');ee=data('singular-euler')['channel_cases'];ind=data('independent')
    assert list(final['absolute_closed_caps'].values())==[2,7,214,4629,137062,3291078]
    assert final['lower']==cost['lower']==3432993 and final['eight_lower']==16634175
    assert final['closed_nine']['by_jet']['9'][:5]==[2852006,383972,53537,1394,169]
    assert data('defect-shapes')['cases']=={'zero':1852}
    assert sum(data('label-parity')['by_grade'].values())-data('label-parity')['by_grade']['5']+8==4985902
    assert data('price-final31-weight')['total']==6182817 and data('price-final-weight')['total']==6360225
    assert (cost['upper'],cost['upper_raw_lower_constituents'],cost['eight_byte_square'])==(88704,2680590528,94283527504392)
    assert len(data('weighted-trees')['rows'])==350
    assert [v['mass_order'] for v in ee]==[1,2] and all(v['reconstructed']==v['Euler_CT'] for v in ee)
    from fractions import Fraction
    assert all(Fraction(v['chart_difference']) and [Fraction(x) for x in v['bare_CT']]==[-Fraction(x) for x in v['Euler_CT']] for v in ee)
    assert ind['characters']['horizontal_strip_dimensions']==392 and ind['characters']['one_two_three_cycle_plethysms']==4229
    assert ind['complete_crossing_table']['default_table_lines']==18453
    assert cost['models']['angular,supplied_duals']['largest_lower_cell'][:4]==['5,0,4','5,0,4',1,3432993]
    assert all(len(x['sha256'])==64 for x in data('literature'))
    return dict(pins=len(f),replays=len(allout),child_cpu_seconds=round(cpu,3),lower=cost['lower'],
        ordinary_upper=data('cayley')['elementary_upper'],raw_upper=data('laurent-upper')['raw_decavalent'],
        graph=cost['models']['angular,supplied_duals']['seconds'],matched_quantum_value=None,
        manifest_sha256=digest(WORK/'A0020-manifest.json'))
if __name__=='__main__':
    switches();k=sys.argv[1] if len(sys.argv)>1 else 'check'
    ans=replay(SETS[k]) if k in SETS else manifest() if k=='manifest' else check() if k=='check' else None
    assert ans is not None;print(json.dumps(ans,indent=2))
