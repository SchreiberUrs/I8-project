"""Verify the A19 receipts, reproduce classical calculations and hash their inputs.

Run from the track with -X utf8 -B. All commands print JSON. The replay
compares newly constructed arrays with the archived NumPy files in memory.
At most two single-threaded calculation processes run simultaneously.
"""
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from subprocess import run
from time import perf_counter
import json
import os
import sys

WORK = Path(__file__).resolve().parent
TRACK = WORK.parent

QUICK = [
    ('normal_vacua', '', 'normal-vacua'),
    ('upper_pencil', '', 'upper-pencil'),
    ('upper_tensor', '', 'upper-tensor'),
    ('euler_benchmark', '', 'euler-benchmark'),
    ('rank_two_shears', '', 'rank-two-shears'),
    ('minor_replay', '1009', 'minor-replay-1009'),
    ('minor_replay', '65537', 'minor-replay-65537'),
    ('metric_exact', '', 'metric-exact'),
    ('eleven_volume', '', 'eleven-volume'),
    ('nine_forms_direct', '', 'nine-forms-direct'),
    ('null_fibre', '', 'null-fibre'),
    ('price', '', 'price'),
    ('primitive_price', '', 'primitive-price'),
    ('primitive_price', 'scalar', 'primitive-price-scalar'),
    ('scalar_price', '', 'scalar-price'),
]
EXTRA = [
    ('four_scalar_counts', 'physical 8', 'four-scalar-eight'),
    ('four_scalar_counts', 'physical', 'four-scalar-physical'),
    ('four_scalar_counts', 'slice', 'four-scalar-slice'),
    ('null_ward_counts', '', 'null-ward-counts'),
    ('other_counts', 'classical', 'null-classical'),
    ('bosonic_counts', '', 'bosonic-counts'),
    ('other_counts', 'bosonic', 'null-bosonic'),
    ('polar_space', '1009 curvature', 'polar-curvature-1009'),
    ('polar_space', '1009 forms', 'polar-forms-1009'),
    ('form_return', '', 'form-return'),
    ('form_invariant_parent', '1009', 'metric-form-invariant-1009'),
    ('metric_parent', '1009', 'metric-parent-p1009'),
    ('soft_mark_counts', '', 'soft-mark-counts'),
]
for prime in ('1009','65537'):
    for name in ('nine_forms','curvature_span','forms_span','forms_extend'):
        EXTRA.append((name,prime,name.replace('_','-')+'-'+prime))

SUPPLEMENT = [
    ('symmetric_vacuum','','symmetric-vacuum'),
    ('schmidt_direct','','schmidt-direct'),
    ('scalar_symmetry','sym-nine','symmetric-nine'),
    ('scalar_symmetry','sym-twist','symmetric-twist'),
    ('scalar_symmetry','eight','bose-eight'),
    ('scalar_price','symmetric','symmetric-price'),
]

BASE = (
    '../PROTOCOL.md','inbox/INSTR-A-0019.md','outbox/REPORT-A-0011.md',
    'outbox/REPORT-A-0012.md','outbox/REPORT-A-0013.md','outbox/REPORT-A-0015.md',
    'outbox/REPORT-A-0018.md','outbox/NOTE-A-0012-19.md','outbox/NOTE-A-0012-21.md',
    'outbox/NOTE-A-0013-2.md','outbox/NOTE-A-0013-6.md','outbox/NOTE-A-0013-10.md',
    'outbox/NOTE-A-0013-11.md','outbox/NOTE-A-0013-13.md',
    '../two-loop-B/outbox/REPORT-B-0004.md','../two-loop-B/outbox/REPORT-B-0009.md',
    '../two-loop-B/outbox/NOTE-B-0009-34.md','../two-loop-B/outbox/REPORT-B-0010.md',
    '../two-loop-B/outbox/REPORT-B-0011.md','../two-loop-B/outbox/REPORT-B-0013.md',
    '../../work/two-loop-strategy/TWO-LOOP-PROOFS.md','../../work/audit-paper3-g1/AUDIT-paper3-g1.md',
    'work/A0012-graph-adjoint.json','work/A0013-final-manifest.json','work/A0015-manifest.json',
)

CHILD = r"""
from contextlib import redirect_stdout
from importlib.util import source_from_cache
from io import StringIO
from pathlib import Path
from time import process_time
import json, os, runpy, sys
work=Path(sys.argv[1]).resolve()
track=work.parent
root=track.parents[2]
script=sys.argv[2]
files=set()
arrays={}
def observed(event,args):
    if event!='open' or not args or not isinstance(args[0],(str,bytes)):return
    raw=os.fsdecode(args[0])
    if raw.lower().endswith('.pyc'):
        try:raw=source_from_cache(raw)
        except ValueError:return
    if not raw.lower().endswith(('.py','.json','.jsonl','.npz','.gz','.zip','.md','.yaml','.npy','.csv','.txt','.tex')):return
    p=Path(raw).absolute()
    if root not in p.parents or (root/'I8-workspace'/'work'/'order2-explicit'/'runtime-local') in p.parents:return
    if p.is_file():files.add(os.path.relpath(p,track).replace(os.sep,'/'))
sys.addaudithook(observed)
import numpy as np
def check_arrays(path,*args,**kwargs):
    if args or Path(path).resolve().parent!=work:raise ValueError('unexpected generated array path')
    with np.load(path,allow_pickle=False) as existing:
        assert set(existing.files)==set(kwargs),str(path)
        for name,x in kwargs.items():
            assert np.array_equal(existing[name],np.asarray(x)),(str(path),name)
    arrays[Path(path).name]=sorted(kwargs)
np.savez_compressed=check_arrays
sys.path.insert(0,str(work))
sys.argv=[str(work/script),*sys.argv[3:]]
out=StringIO();start=process_time()
with redirect_stdout(out):runpy.run_path(str(work/script),run_name='__main__')
print(json.dumps(dict(answer=json.loads(out.getvalue()),inputs=sorted(files),arrays=arrays,cpu=round(process_time()-start,3))))
"""

def data(name):
    return json.loads((WORK/('A0019-'+name+'.json')).read_bytes())


def switches():
    if any((p/f).is_file() for p in (TRACK,TRACK.parent) for f in ('STOP','PAUSE')):
        raise SystemExit('worker control file present')


def exact_part(obj,price,depth=0):
    if isinstance(obj,list):
        return [exact_part(x,price,depth+1) for x in obj]
    if not isinstance(obj,dict):
        return obj
    clean={}
    for k,v in obj.items():
        if k in ('primes_seconds','primes_and_seconds'):
            clean[k]=[row[0] for row in v]
        elif k=='seconds' and (depth==0 or not price):
            continue
        elif k.endswith('_seconds') and not price:
            continue
        else:
            clean[k]=exact_part(v,price,depth+1)
    return clean


def replay_one(item):
    switches()
    name,arg,expect=item
    child_env={**os.environ,'PYTHONDONTWRITEBYTECODE':'1','OPENBLAS_NUM_THREADS':'1',
               'OMP_NUM_THREADS':'1','MKL_NUM_THREADS':'1'}
    cmd=[sys.executable,'-X','utf8','-B','-c',CHILD,str(WORK),'A0019_'+name+'.py',*arg.split()]
    child=run(cmd,cwd=TRACK,env=child_env,capture_output=True)
    if child.returncode:
        raise RuntimeError(expect+' '+child.stderr.decode('utf-8',errors='replace'))
    result=json.loads(child.stdout)
    expected=data(expect)
    if expect in ('four-scalar-physical','four-scalar-slice'):
        expected.setdefault('tangent_dimension',9)
        expected.setdefault('external_normal_weight',0)
    a,b=[exact_part(row,'price' in expect) for row in (result['answer'],expected)]
    assert a==b,(expect,[k for k in set(a)|set(b) if a.get(k)!=b.get(k)])
    return expect,result


def replay(tests):
    start=perf_counter()
    traced=set();arrays={};times={}
    with ThreadPoolExecutor(max_workers=2) as pool:
        for name,row in pool.map(replay_one,tests):
            traced.update(row['inputs']);arrays.update(row['arrays']);times[name]=row['cpu']
    return dict(exact_outputs=list(times),recomputed_arrays=arrays,project_inputs=sorted(traced),
                child_cpu_seconds=times,total_child_cpu_seconds=round(sum(times.values()),3),
                wall_seconds=round(perf_counter()-start,3),full_quantum_runs=0)


def digest(path):
    with path.open('rb') as stream:
        h=sha256()
        for block in iter(lambda:stream.read(4<<20),b''):h.update(block)
    return h.hexdigest()


def manifest():
    tracked=set(BASE)|set(data('replays')['project_inputs'])|set(data('supplement-replays')['project_inputs'])
    tracked.update('outbox/NOTE-A-0019-'+str(k)+'.md' for k in range(1,19))
    for pattern in ('A0019_*.py','A0019-*.npz','A0019-*.json'):
        tracked.update('work/'+p.name for p in WORK.glob(pattern)
                       if p.name not in ('A0019-manifest.json','A0019-verification.json','A0019-quick.json'))
    return {s:digest(TRACK/s) for s in sorted(tracked)}


def check():
    files=manifest()
    assert files==data('manifest'),'input or receipt hash mismatch'
    replayed=data('replays');assert set(replayed['exact_outputs'])=={r[-1] for r in QUICK+EXTRA}
    rechecked=data('supplement-replays');assert set(rechecked['exact_outputs'])=={r[-1] for r in SUPPLEMENT}
    p=data('scalar-price');d=data('price')['support'];g=data('four-scalar-physical')
    cap=[g['by_grade'][str(n)][0] for n in range(5,10)]
    s=1+28+64426+180896455+sum(cap)
    assert s==p['elementary_lower']==13543841251493
    e=data('upper-pencil')
    assert e['slopes']*e['nodes_per_slope']*501==e['proper_mass_tests']==1737468
    assert e['elementary_single_species_upper_bound']==p['elementary_upper']==25635456
    assert p['total']==s+p['elementary_upper'] and p['eight_byte_classical_square']==8*s*s
    u=data('upper-tensor');assert Fraction(u['reconstructed'])==Fraction(u['original'])==Fraction(3,1408)
    b=data('euler-benchmark');q=b['benchmark']
    assert q['bare_difference'] and (q['bare_difference']+q['endpoint_difference'])%b['prime']==0
    assert data('normal-vacua')['four_null_gravitons']['integer_minor']==2**32
    for prime,curv,forms in [(1009,62,660),(65537,64855,22490)]:
        x=list(data('minor-replay-'+str(prime))['receipts'].values())
        assert [y['determinant'] for y in x]==[curv,forms]
        assert sum(len(y['checks']) for y in x)==31
    assert (d['live']['elementary'],d['all_classical']['elementary'])==(127645483575606424,1969527794280724002)
    refined=data('symmetric-price');nc=data('symmetric-nine');nt=data('symmetric-twist')
    assert all(a[:3]==b[:3] and a[3]>=abs(b[3]) and (a[3]+b[3])%2==0 for a,b in zip(nc['rows'],nt['rows']))
    grades=[(nc['by_grade'][str(n)]+nt['by_grade'][str(n)])//2 for n in range(6,10)]
    ns=1+28+64426+180896455+616+sum(grades)
    assert ns==refined['elementary_lower']==1159760713675 and refined['total']==ns+p['elementary_upper']
    assert refined['eight_byte_classical_square']==8*ns**2
    v=data('symmetric-vacuum');z=data('schmidt-direct')
    assert [row['block_determinant_product'] for row in v['cases']]==[43,6617]
    assert all(len(row['schur_blocks'])==95 and row['cyclic_Clifford_orbit']==2**32 for row in v['cases'])
    assert [row['determinant_product'] for row in z['known']]==[43,6617] and z['independent']['determinant_product']
    return dict(pinned_files=len(files),replayed_outputs=len(replayed['exact_outputs'])+len(rechecked['exact_outputs']),
                recalculated_array_archives=len(replayed['recomputed_arrays']),
                total_child_cpu_seconds=round(replayed['total_child_cpu_seconds']+rechecked['total_child_cpu_seconds'],3),
                primitive_lower=ns,primitive_upper=p['elementary_upper'],strict_ghost_one_lower_at_least=2,
                normalized_upper_benchmark=u['reconstructed'],matched_quantum_value=None,
                manifest_sha256=digest(WORK/'A0019-manifest.json'))


if __name__=='__main__':
    switches()
    mode=sys.argv[1] if len(sys.argv)>1 else 'check'
    if mode in ('quick','replay','supplement'):
        result=replay(QUICK if mode=='quick' else SUPPLEMENT if mode=='supplement' else QUICK+EXTRA)
    elif mode=='manifest':
        result=manifest()
    elif mode=='check':
        result=check()
    else:
        raise SystemExit('use quick, replay, supplement, manifest or check')
    print(json.dumps(result,indent=2))
