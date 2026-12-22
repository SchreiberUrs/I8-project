"""Sequential A22 replay with algebraic outputs checked apart from fresh timing measurements."""
from pathlib import Path
from subprocess import run
from time import perf_counter
from hashlib import sha256
from fractions import Fraction as Q
import os,sys,json
from A0019_verify import CHILD,digest,switches
WORK=Path(__file__).resolve().parent;TRACK=WORK.parent
def read(k):return json.loads((WORK/('A0022-'+k+'.json')).read_bytes())
def group(s):return [(k,'',k.replace('_','-')) for k in s.split()]
SETS={
 'fibre':group('rank_three rank_three_syzygies rank_three_waves horizontal orthogonal orthogonal_components orthogonal_twist support support_twist high_weight three_spherical three_parity angular_grades double_angle grassmann_period'),
 'tensor':group('hard_flux flux_space flux_support four_edge pauli_maxwell fermion_vacua')+[('mixed_sew','3 4','mixed-sew'),('rank_three_period','3','rank-three-period')],
 'oldflow':[('ward_flow',' '.join(str(x['stationary_index']) for x in read('ward-first')['rows']),'ward-first'),('flow','check','flow-controls'),('flow','nine','flow-nine'),('flow','small','flow-small'),('all_normal','outer','all-normal-outer'),('all_normal','merge','all-normal-merge')],
 'basis':[('price','short initial','price-initial'),('joint','price-initial 0 100','joint-first'),('price','short','price-joint1'),('dressed','','dressed-first'),('compiled','','compiled-all')],
 'weight':[('weight_trees',str(i),'weight-trees-'+str(i)) for i in (1,2,3)]+[('boost_price','all','boost-price'),('schedule','','schedule')],
 'material':[('material','coverage','material-coverage'),('material','frontier','material-frontier'),('condition_material','coverage','condition-coverage'),('boost_screens','bare','boost-material'),('boost_screens','merger','boost-one-merger'),('boost_reprice','all','boost-reprice'),('joint_schedule','','joint-schedule')],
 'quartet':[('quartet_price','norm','quartet-normal'),('quartet_price','1 SSsame-xxsame-Sxsame-SCsame-xCsame-SHsame-xHsame','quartet-candidates-1'),('quartet_price','2 SCsame 2 4 6 8 10','quartet-candidates-2')],
 'angles':[('angle_price',str(k)+' mixed-form-metric 202 402 404 602 604 606 802 804 1002','angle-price-'+str(k)) for k in (2,3)]+[('angle_schedule','','angle-schedule'),('closed_words','','closed-words')]
}
SETS['ward']=[('fixed_parity','','fixed-parity'),('two_fixed','','two-fixed'),('number_price','extreme','number-extreme'),('number_price','two','number-two'),('number_select','plain number-extreme number-two','number-select')]
SETS['compilation']=[('compiled_extra','','compiled-extra'),('compiler_price','','compiler-price'),('hybrid','plain 18','hybrid-plain'),('compiler_frontier','hybrid-plain','compiler-frontier'),('hybrid','compiler-frontier 32','hybrid-joint'),('compiler_frontier','hybrid-joint compiler-frontier','compiler-extended'),('hybrid','compiler-extended 40','hybrid-extended'),('spin_price','compiler-frontier 100 mixed-metric 2 separate-hybrid','spin-price-pilot')]
SETS['physics']=[('spectator','','spectator'),('short_tensor','','short-tensor'),('conditioned_sew','3 4','conditioned-sew'),('boson_tree','','boson-tree'),('compiled_maxwell','','compiled-maxwell'),('balanced','3 4 5 6','balanced')]
PRICED={'compiler_price','hybrid','number_price','number_select','price','boost_price','boost_reprice','schedule','joint_schedule','angle_schedule','angle_price','quartet_price'}
def clean(x,timing,root=True):
    if isinstance(x,list):return [clean(v,timing,False) for v in x]
    if not isinstance(x,dict):return x
    return {k:clean(v,timing,False) for k,v in x.items() if not (k=='seconds' and (root or timing) or timing and (k.endswith('_seconds') or k=='numerator_seconds'))}
def firstdiff(a,b,s=''):
    if isinstance(a,dict) and isinstance(b,dict):
        if set(a)!=set(b):return s+' keys '+str(set(a)^set(b))
        for k in a:
            if a[k]!=b[k]:return firstdiff(a[k],b[k],s+'/'+k)
    if isinstance(a,list) and isinstance(b,list) and len(a)==len(b):
        for i,(x,y) in enumerate(zip(a,b)):
            if x!=y:return firstdiff(x,y,s+'/'+str(i))
    return s+' '+str(a)[:90]+' vs '+str(b)[:90]
def replay(seq):
    st=perf_counter();refs=set();cpus={}
    env=dict(os.environ,PYTHONDONTWRITEBYTECODE='1',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
    for f,ar,key in seq:
        switches();p=run([sys.executable,'-X','utf8','-B','-c',CHILD,str(WORK),'A0022_'+f+'.py',*ar.split()],cwd=TRACK,env=env,capture_output=True)
        if p.returncode:raise RuntimeError(key+' '+p.stderr.decode('utf-8',errors='replace')[-3000:])
        obj=json.loads(p.stdout);a,b=[clean(v,f not in PRICED) for v in (obj['answer'],read(key))]
        if a!=b:raise RuntimeError(key+' '+firstdiff(a,b))
        cpus[key]=obj['cpu'];refs.update(obj['inputs'])
    return dict(outputs=list(cpus),elapsed_seconds=perf_counter()-st,child_cpu_seconds=cpus,observed_inputs=sorted(refs))
def manifest():
    src=set()
    for key in SETS:src.update(read('replay-'+key)['observed_inputs'])
    src.update('work/'+p.name for pat in ('A0022*.py','A0022*.cs','A0022*.exe','A0022-*.json') for p in WORK.glob(pat) if p.name not in ['A0022-manifest.json','A0022-verification.json','A0022_seven_bosons.py'])
    src.update(('inbox/INSTR-A-0022.md','inbox/INSTR-A-0023.md','../PROTOCOL.md','outbox/REPORT-A-0021.md','outbox/REPORT-A-0019.md','../two-loop-D/outbox/REPORT-D-0001.md','work/A0020Crossing.exe','work/A0020Crossing.cs','../two-loop-B/outbox/REPORT-B-0019.md','../two-loop-B/work/B19-manifest.json','../two-loop-B/work/B19TorusTrees.exe','../two-loop-B/work/B19TorusTrees.cs'))
    src.update('outbox/'+p.name for p in (TRACK/'outbox').glob('NOTE-A-0022-*.md'))
    for p in (TRACK.parent/'two-loop-B'/'outbox').glob('NOTE-B-0019-*.md'):src.add(os.path.relpath(p,TRACK).replace(os.sep,'/'))
    return {p:digest(TRACK/p) for p in sorted(src)}
def check():
    d=read('manifest')
    for p,h in d.items():assert digest(TRACK/p)==h,p
    count=0;cpu=0.
    for key,files in SETS.items():
        v=read('replay-'+key);assert v['outputs']==[k for f,a,k in files]
        assert set(v['observed_inputs']).issubset(d),key
        count+=len(files);cpu+=sum(v['child_cpu_seconds'].values())
    support=read('angle-schedule')['total'];assert support==2746742
    assert read('grassmann-period')['all_symbolic_direct_comparisons']==135 and read('four-edge')['independent_symbolic_equalities']==135
    assert Q(read('pauli-maxwell')['stripped_residue'])==Q(35059858814274363601642877635597133827,156826320007500)
    assert all(Q(a['stripped_integrand'])==Q(a['reverse'])!=0 for a in read('mixed-sew')['cases'])
    # Each signed multiplicity in the folded character is a trace on a subquotient of
    # the full residual Fock module. Its magnitude is at most 2^(8*(n-4)).
    # The candidate centred at the first prime obeys the second congruence too.
    p1,p2=1000000007,1000003
    assert 2**(8*(9-4))+p1//2 < p1*p2
    branches=read('three-parity')['rows']
    assert branches['8']['below_boost']['12']==56244 and branches['9']['below_boost']['12']==1498589
    assert 1+sum(x['new_total'] for x in read('angle-schedule')['per_arity'].values())==support
    fixed=read('fixed-parity')
    ward_ranks=sum(x['exterior_rank_tests'] for x in fixed['collinear_certificates'])
    assert ward_ranks==3091 and sorted(map(int,fixed['arities']['9']['fixed_particle_patterns']))==[2,4,6,8]
    hard=read('two-fixed')
    assert hard['two_fixed_minor_count']==130 and all(x['rank']==16 and int(x['minor']) for x in hard['collinear_hard_pairs'])
    sel=read('number-select');results=sel['results'];prices={}
    for tag,v in results.items():
        rows=v['allocations'];assert sum(x['rows'] for x in rows)==support
        assert abs(sum(x['cell'] for x in rows)-v['lower'])<=2
        assert abs(sum(v[k] for k in ('lower','upper','tomography','periods'))-v['seconds'])<=2
        prices[tag]=v['seconds']
    assert prices['direct']==4175403099448759.0 and prices['angular']==4176570901996303.0
    assert prices['direct_only']==5677883118327679.0 and prices['angular_only']==5671737259972921.0
    vmax=max(results['direct']['allocations'],key=lambda x:x['cell'])
    assert (vmax['rank'],vmax['boost'],vmax['rows'],vmax['maximum']['outer'])==(6,2,201435,'5,2,2')
    assert sel['profiles']==13989 and sel['reconstructed_placements']==84452161
    short=read('short-tensor');assert (short['comparisons'],short['nonzero'])==(370,325)
    assert all(x['complete_components']==843975 for x in read('compiled-maxwell')['cases'])
    assert all(x['sum_oriented_flags']==384 and x['forward']['scalar_products_blocked']==9187216 for x in read('conditioned-sew')['cases'])
    assert len(read('balanced')['rows'])==11
    return dict(pinned_files=len(d),replayed=count,child_cpu_seconds=round(cpu,3),support=support,
        fixed_parity_exterior_ranks=ward_ranks,two_fixed_minors=hard['two_fixed_minor_count'],direct_forecast=prices['direct'],
        separate_direct_forecast=prices['direct_only'],largest_cell=dict(rank=6,external='5H 2C 2psi',rows=vmax['rows'],worker_seconds=vmax['cell']),
        manifest_sha256=digest(WORK/'A0022-manifest.json'),matched_anomaly_value=None)
if __name__=='__main__':
    switches();mode=sys.argv[1];q=replay(SETS[mode]) if mode in SETS else manifest() if mode=='manifest' else check() if mode=='check' else None
    if q is None:raise ValueError(mode)
    print(json.dumps(q,indent=2))
