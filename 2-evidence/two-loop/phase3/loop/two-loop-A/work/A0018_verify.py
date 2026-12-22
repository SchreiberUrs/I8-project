"""Regenerate A18 exact receipts, trace project inputs, and verify pinned hashes.

Commands print JSON and are read only. Use the dedicated A18 source script
for the version-pinned in-memory PDF recheck. Timing is not a pass condition.
"""
from fractions import Fraction as Q
from hashlib import sha256
from math import prod
from pathlib import Path
from subprocess import run
from time import perf_counter
import json
import os
import sys

WORK=Path(__file__).resolve().parent
TRACK=WORK.parent
TESTS=('pair','canonical','source_split','detector','weyl_metric','ghost_scope',
       'kernel_scope','boundary','profile','energy_cut')
BASE=('inbox/INSTR-A-0018.md','../PROTOCOL.md','outbox/REPORT-A-0001.md','outbox/REPORT-A-0003.md',
      'outbox/REPORT-A-0012.md','outbox/REPORT-A-0013.md','outbox/REPORT-A-0017.md',
      'outbox/NOTE-A-0012-19.md','outbox/NOTE-A-0012-20.md','outbox/NOTE-A-0012-21.md',
      'outbox/NOTE-A-0012-22.md','outbox/NOTE-A-0013-10.md','outbox/NOTE-A-0017-9.md',
      '../../work/two-loop-strategy/TWO-LOOP-PROOFS.md','../../work/audit-paper3-g1/AUDIT-paper3-g1.md',
      '../two-loop-B/outbox/REPORT-B-0009.md','../../../I8/2-evidence/two-loop/gateA/GATE-A2.md',
      'work/A0012-graph-adjoint.json','work/A0017-hamiltonian-pilot.json','work/A0013-block-price.json',
      'work/A0018_sources.py','work/A0016_sources.py','work/A0018-primary-sources.json',
      'work/A0018-source-recheck.json','work/A0018_verify.py','work/A0018-replays.json')

CHILD=r"""
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
from time import process_time
import json,os,runpy,sys
work=Path(sys.argv[1]).resolve()
track=work.parent
root=track.parents[2]
filename=sys.argv[2]
files=set()
def observed(event,args):
    if event!='open' or not args or not isinstance(args[0],(str,bytes)):return
    name=os.fsdecode(args[0])
    if not name.lower().endswith(('.py','.json','.npz','.gz','.zip','.md','.yaml','.npy','.csv','.txt')):return
    p=Path(name).absolute()
    if root not in p.parents:return
    if (root/'I8-workspace'/'work'/'order2-explicit'/'runtime-local') in p.parents:return
    if p.is_file():files.add(os.path.relpath(p,track).replace(os.sep,'/'))
sys.addaudithook(observed)
sys.path.insert(0,str(work));sys.argv=[str(work/filename)]
output=StringIO();start=process_time()
with redirect_stdout(output):runpy.run_path(str(work/filename),run_name='__main__')
print(json.dumps(dict(answer=json.loads(output.getvalue()),inputs=sorted(files),cpu_seconds=round(process_time()-start,3))))
"""


def load(name):
    return json.loads((WORK/name).read_bytes())


def receipt(test):
    return 'A0018-'+test.replace('_','-')+'.json'


def controlled():
    return any((p/x).is_file() for p in (TRACK,TRACK.parent) for x in ('STOP','PAUSE'))


def exact_part(result):
    return {k:v for k,v in result.items() if not k.endswith('cpu_seconds')}


def replays():
    inputs=set();stats={};wall=perf_counter()
    env={**os.environ,'PYTHONDONTWRITEBYTECODE':'1','OPENBLAS_NUM_THREADS':'1',
         'OMP_NUM_THREADS':'1','MKL_NUM_THREADS':'1'}
    for name in TESTS:
        if controlled():raise SystemExit('track control file')
        file='A0018_'+name+'.py'
        start=perf_counter()
        child=run([sys.executable,'-X','utf8','-B','-c',CHILD,str(WORK),file],
                  cwd=TRACK,env=env,capture_output=True)
        if child.returncode:raise RuntimeError(name+': '+child.stderr.decode('utf-8',errors='replace'))
        row=json.loads(child.stdout)
        assert exact_part(row['answer'])==exact_part(load(receipt(name))),name
        inputs.update(row['inputs'])
        stats[name]=dict(child_cpu_seconds=row['cpu_seconds'],wall_seconds=round(perf_counter()-start,3))
    return dict(exact_replays=list(TESTS),times=stats,traced_project_inputs=sorted(inputs),
                total_child_cpu_seconds=round(sum(x['child_cpu_seconds'] for x in stats.values()),3),
                wall_seconds=round(perf_counter()-wall,3),full_quantum_rows_run=0)


def manifest():
    inputs=set(BASE)|set(load('A0018-replays.json')['traced_project_inputs'])
    for i in range(1,9):inputs.add('outbox/NOTE-A-0018-'+str(i)+'.md')
    for s in TESTS:inputs.update(('work/A0018_'+s+'.py','work/'+receipt(s)))
    return {s:sha256((TRACK/s).read_bytes()).hexdigest() for s in sorted(inputs)}


def check():
    hashes=manifest()
    assert hashes==load('A0018-manifest.json')
    repeat=load('A0018-replays.json')
    assert repeat['exact_replays']==list(TESTS) and repeat['total_child_cpu_seconds']<10000
    catalog=load('A0018-primary-sources.json')
    online=load('A0018-source-recheck.json')
    assert {r['arxiv']:r['pdf_sha256'] for r in catalog['versioned_pdfs']}==online['refetched_pdfs']
    assert [r['metadata_sha256'] for r in catalog['diaz_bibliography']]==online['stable_Diaz_metadata']
    d=load(receipt('detector'));p=load(receipt('pair'));s=load(receipt('source_split'))
    assert d['source']['paired_normalized_reference']=='1'
    assert d['source']['graph_identity_columns']==787
    assert d['source']['homogeneous_primitive_columns']+d['source']['relative_columns']==430
    assert d['source']['source_sha256']==load('A0012-graph-adjoint.json')['classical_source_sha256']
    assert s['current_tensor_reassemblies']==379742 and s['normal_condition_ranks']==[5,10,10,11]
    assert s['dressed_current_components']['S/0/both']==462 and s['actual_single_charge_masses']==508
    assert p['graded_Jacobi_fixtures']==1331 and p['secondary_transfer']['cone_homotopies']==144
    assert load(receipt('canonical'))['canonical']['physical_boson_configurations']==[44,84]
    scr=load(receipt('ghost_scope'))['screened'];parts=scr['screened_source_placements']
    assert sum(parts.values())==6543582
    assert all(scr['bare_neutral_minimum'][k]>scr['canonical_neutral_field_ceiling'][k] for k in parts)
    heat=load(receipt('kernel_scope'))
    assert heat['endpoints']['maximum_derivatives_on_contracted_kernels']=={'DD':1,'DS':0,'SS':0}
    profile=load(receipt('profile'))['truncations']
    ratio=Q(heat['profile']['mixture_ratio'])
    assert ratio==Q(profile['0']['finite_ratio']) and ratio!=1
    assert Q(1,2000)<Q(profile['10']['relative_difference'])<Q(1,1900)
    assert Q(heat['profile']['coefficient_of_C1'])+Q(heat['profile']['coefficient_of_C2'])==1
    assert load(receipt('boundary'))['density_identities']==48
    assert Q(load(receipt('weyl_metric'))['d10_trace_coefficient'])==Q(-309,8)
    cut=load(receipt('energy_cut'))
    assert all(Q(c['raw_energy_pole_trace'])*prod(c['signed_twice_energies'])==16307453952 for c in cut['clocks'])
    return dict(verified_pins=len(hashes),replayed_exact_scripts=len(TESTS),
                verified_versioned_pdfs=len(catalog['versioned_pdfs']),Diaz_bibliographic_records=2,
                normalized_classical_row='1',screened_raw_upper='0',
                screened_source_placements=sum(parts.values()),matched_quantum_row=None,
                total_replay_child_cpu_seconds=repeat['total_child_cpu_seconds'],
                manifest_sha256=sha256((WORK/'A0018-manifest.json').read_bytes()).hexdigest())


if __name__=='__main__':
    if controlled():raise SystemExit('track control file')
    mode=sys.argv[1] if len(sys.argv)>1 else 'check'
    if mode not in ('check','manifest','replay'):raise SystemExit('use check, replay or manifest')
    data=replays() if mode=='replay' else manifest() if mode=='manifest' else check()
    print(json.dumps(data,indent=2))
