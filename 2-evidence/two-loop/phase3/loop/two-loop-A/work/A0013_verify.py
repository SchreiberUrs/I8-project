"""Build or check the immutable A13 replay packet. Prints JSON, never writes.
Use python -X utf8 -B A0013_verify.py quick for a bounded independent replay.
Use "all" to repeat every reported benchmark sequentially on one process.
"""
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
from math import factorial
from time import perf_counter
import ast,json,os,re,subprocess,sys
ROOT=Path(__file__).resolve().parent
TRACK=ROOT.parent;LOOP=TRACK.parent;PROJECT=LOOP.parent;B=LOOP/'two-loop-B'
MANIFEST=ROOT/'A0013-final-manifest.json'
VERIFY=ROOT/'A0013-verification.json'
def controls():
    if any((p/n).is_file() for p in (LOOP,TRACK) for n in ('STOP','PAUSE')):raise SystemExit('control file')
def get(s):return json.loads((ROOT/(s+'.json')).read_bytes())
def digest(path):
    h=sha256()
    with path.open('rb') as f:
        for data in iter(lambda:f.read(1048576),b''):h.update(data)
    return h.hexdigest()
def rel(path):return Path(os.path.relpath(path,TRACK)).as_posix()
def sources():
    imports=set();todo=list(ROOT.glob('A0013_*.py'))
    while todo:
        path=todo.pop()
        if path in imports:continue
        imports.add(path)
        doc=ast.parse(path.read_text(encoding='utf-8-sig'))
        for node in ast.walk(doc):
            names=[a.name for a in node.names] if isinstance(node,ast.Import) else [node.module] if isinstance(node,ast.ImportFrom) and node.module else []
            for name in names:
                dep=ROOT/(name.split('.')[0]+'.py')
                if dep.is_file() and dep not in imports:todo.append(dep)
    return imports
def manifest():
    controls();a12=ROOT/'A0012-final-manifest.json'
    files=sources()|{p for p in ROOT.glob('A0013-*.json') if p not in (MANIFEST,VERIFY)}
    files.update(TRACK.joinpath('outbox').glob('NOTE-A-0013-*.md'))
    files.update([a12,TRACK/'outbox/REPORT-A-0012.md',LOOP/'PROTOCOL.md'])
    for n in (13,14):files.add(TRACK/'inbox'/f'INSTR-A-{n:04d}.md')
    for n in (31,32,34,35,38,39):files.add(B/'outbox'/f'NOTE-B-0009-{n}.md')
    files.add(B/'outbox/REPORT-B-0009.md')
    for s in ('zero-recoil','flux-blocks','flux-recheck','flux-paths','pole-circuit','pole-recheck','symmetric-transfer','quintic-all'):
        files.add(B/'work'/('B9-'+s+'.json'))
    for s in ('onepoint-upper','nine-plane','upper-payload-231','ambient-action-blocks','physical-spin11',
              'ordinary-species','grouped-price','price','lower-chart-dimensions','plane-action-dims','direct-probe-counts',
              'cancelled-top-words','top-boost-routes','lower-periods-4','lower-periods-6','reduced-bubble-period-4',
              'reduced-bubble-period-6','reduced-bubble-period-8','reduced-bubble-period-10','multiray-fp-1',
              'detector-grid','short-pair-weights','complete-short-bubble','schwinger-check','adjoint-circuit'):
        files.add(ROOT/('A0012-'+s+'.json'))
    data=json.loads(a12.read_bytes())
    # The inherited packet already pins the external archived matrices. Add
    # the public D9 source and signed upper compressed file to this packet.
    d9=PROJECT.parent/'I8/2-evidence/provenance/collab/certificates/order3-centered-separation/order3-centered-separation.zip'
    assert digest(d9)==data['external_inputs'][str(d9)]
    files.update([d9,ROOT/'A0012-upper-payload-231.jsonl.gz'])
    for filename in ('gram-common-factor-6.npz','gram-affine-ward-6.npz'):
        saved=PROJECT/'vendor/Codex/I8-allorder/night-rank4'/filename
        old_hash=next(v for p,v in data['external_inputs'].items() if Path(p).name==filename)
        assert digest(saved)==old_hash
        files.add(saved)
    for p in files:
        assert p.is_file(),p
        if p.parent==ROOT and p.name.startswith('A0012') and p.name in data['source_and_receipt_sha256']:
            assert data['source_and_receipt_sha256'][p.name]==digest(p),p
    return dict(instructions=['INSTR-A-0013','INSTR-A-0014'],sha256={rel(p):digest(p) for p in sorted(files)},
        scope='Frozen local source import closure, A13 receipts and interim notes, the specified A12/B9 inputs, raw signed upper and the public D9 source. The A12 manifest separately pins its private archive and pre-existing inputs. Both private matrix digests are also checked against the project archive. Times are machine observations; reruns compare exact values.',
        commands=['python -X utf8 -B work/A0013_verify.py check','python -X utf8 -B work/A0013_verify.py quick','python -X utf8 -B work/A0013_verify.py all'])
def conclusions():
    ward=get('A0013-form-ward-counts');pole=get('A0013-pole-price');block=get('A0013-block-price')
    assert ward['old_design']==94590165425197772761 and ward['surviving_design']==3198123433590547908
    assert int(ward['CRT'])>2*int(ward['bound'])
    assert pole['pole_dense_quantum_rows']==[587951075214796146234,587951075214856726496]
    assert get('A0013-lower-price')['rank_interval']==[611543860075747722,612163396093896615]
    assert block['support']==612163396093896615 and block['maximum_final_rigid_rows']==619536018148893
    assert block['graded_dense_reference']['biggest_pure_ninth_local_rank']==112909297744210058
    assert block['models']['graded_Ward,B9.3,given_duals']['placements']['direct']==654185737943967908
    assert get('A0013-stationary-pole-price')['routes']['9']['probe_ceiling']==38592838427527061745
    assert max(v for v in block['graded_action_rows'].values())==112909297744210058
    geo=get('A0013-gram-target');assert geo['geometry']['disjoint_shear_tests']==171006 and geo['geometry']['partitions_total']==115975
    assert geo['symbolic_counts']['9']['after']==46 and geo['geometry']['masses']==508
    a=get('A0013-angular-transfer');assert a['checks']==48 and all(Q(r['direct'])==Q(a['multipliers'][str(r['spin'])])*Q(r['conditioned']) for r in a['rows'])
    assert len(get('A0013-covariance-log')['comparisons'])==48
    assert len(get('A0013-riesz-theta')['cases'])==36
    assert get('A0013-three-path-sum_6-1-check')['independent_control']['individual_order_and_projective_evaluations']==720
    z=get('A0013-three-path-sum_10-5-all');assert (z['ordered_graphs'],z['universal_Fourier_keys'],z['pole'])==(130636800,1125,'66574282/2431')
    assert get('A0013-summed-paths_10-2-sum')['ordered_words']==factorial(10)
    by=get('A0013-upper-prune')['bins']
    assert [sum(v[m] for v in by.values()) for m in ('physical','FP')]==[291686209920,45385044480]
    assert get('A0013-neutral-words')['RS_image_ranks']==[229,162,108,39,9,0]
    assert get('A0013-fp-form-endpoints')['checks']==63
    assert sum(x['coefficients_compared'] for x in get('A0013-fp-direct-sew')['rows'])==120
    assert get('A0013-fp-double-path_10-10-word-strict')['period']==get('A0012-multiray-fp-1')['strict']
    periods={}
    for n,s in ((4,2),(6,2),(8,4),(10,4)):
        f=f'A0013-fp-double-path_{n}-{s}-sum-';v=get(f+'pole')['period'];assert get(f+'pole_angular')['period']==v;periods[n]=v
    assert periods[10]=='8745479484324029420473395019776/770201575'
    q=get('A0013-quartic-null-test');assert q['counts']==[69510,74448,1422]
    assert len(q['orientation_identity_per_order'])==24 and sum((Q(v) for _,_,v in q['orientation_identity_per_order']),Q())==4*Q(q['complete_one_family_minus_two'])
    assert q['complete_one_family_minus_two']=='-175848812885311488/296231375'
    sensitivity=get('A0013-transfer-sensitivity')
    assert sensitivity['through_eight_pole_rank_lower']==4405974921163766208
    species=get('A0013-target-species')
    assert species['structural_edges']==85 and len(species['distances'])==30 and max(species['distances'].values())==7
    shape=get('A0013-quartic-shape');A,B=map(Q,shape['coefficients_sigma2_5_and_sigma2_2_stu_2'])
    assert (A,B)==(Q(-23717,39371740087680),Q(-141289411,5659687637604000))
    assert len(shape['checks'])==5 and all(Q(r['value'])==A*r['basis'][0]+B*r['basis'][1] for r in shape['checks'])
    assert int(shape['first_two_rows_determinant'])==60484999423596901171200
    null=get('A0013-null-family_10-sum');ctl=get('A0013-null-family_10-word')
    assert null['labelled_long_orders']==3628800 and null['rank']==3 and Q(null['period_minus_two']).denominator==493
    assert null['nontrivial_channels']==1002 and ctl['momenta']==null['momenta'] and len(ctl['word_checks'])==2
    assert null['transfer_counts']['polynomial_terms_at_full']==2970
    return dict(status='b',fixed_support=ward['surviving_design'],reordered_support=block['support'],
        original_quantum_with_without_B9=[block['models'][f'fixed_A12,{m},given_duals']['quantum_seconds'] for m in ('B9.3','ordinary')],
        reordered_quantum_with_without_B9=[block['models'][f'graded_Ward,{m},given_duals']['quantum_seconds'] for m in ('B9.3','ordinary')],
        separate_four_particle_zero_test_seconds=q['worker_seconds'])
def clean(value):
    if isinstance(value,list):return [clean(v) for v in value]
    if isinstance(value,dict):
        out={}
        for k,v in value.items():
            if k=='receipts':out[k]=[[a[0],*a[2:]] for a in v]
            elif k=='primes_and_seconds':out['primes']=[a[0] for a in v]
            elif k in ('seconds','elapsed_seconds','time_to_recheck') or 'seconds' in k:continue
            else:out[k]=clean(v)
        return out
    return value
def replay(path):
    b=path.stem.split('_',1);script=b[0].replace('-','_')+'.py';args=[] if len(b)==1 else b[1].split('-')
    if script=='A0013_pole_dimensions.py' and args[:1]==['st']:args=['-'.join(args)]
    before=json.loads(path.read_bytes())
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',PYTHONDONTWRITEBYTECODE='1')
    result=subprocess.run([sys.executable,'-X','utf8','-B',str(ROOT/script),*args],cwd=TRACK,env=env,
        stdout=subprocess.PIPE,stderr=subprocess.PIPE,encoding='utf-8',check=False)
    if result.returncode:raise RuntimeError(result.stderr[-1400:] or result.stdout[-1400:])
    fresh=json.loads(result.stdout)
    assert clean(fresh)==clean(before),path.name
    return path.name
def main(mode):
    controls();st=perf_counter()
    if mode=='build':return manifest()
    cert=json.loads(MANIFEST.read_bytes())
    for p,h in cert['sha256'].items():
        controls();assert digest(TRACK/p)==h,p
    v=conclusions();selected=[]
    if mode=='all':selected=[TRACK/s for s in cert['sha256'] if s.startswith('work/A0013-') and s.endswith('.json')]
    elif mode=='quick':
        selected=[ROOT/('A0013-'+s+'.json') for s in ('gram-target','fp-direct-sew','quartic-null-test','quartic-shape','block-price')]
    elif mode!='check':raise ValueError(mode)
    tests=[]
    for p in selected:
        controls();tests.append(replay(p))
    return dict(mode=mode,hashes_verified=len(cert['sha256']),manifest_sha256=digest(MANIFEST),numerical_cross_checks=v,
        fresh_exact_replays=tests,seconds=perf_counter()-st)
if __name__=='__main__':print(json.dumps(main(sys.argv[1]),indent=2))
