"""Assemble the immutable soft-read replay manifest. Only this script's
explicit --record mode writes the A10 manifest inside track A."""
from pathlib import Path
from hashlib import sha256
import ast,os,sys,json
from replay_A0010 import W,digest,controls
from contextlib import redirect_stdout
from io import StringIO
def build():
    controls();b=W.parents[1]/'two-loop-B/work';space=W.parents[2]
    m9=json.loads((W/'A0009-certificate.json').read_bytes())
    inputs={};receipts={}
    def add(path,table=inputs):
        p=Path(path).resolve();assert p.is_file(),p
        name=Path(os.path.relpath(p,W)).as_posix()
        if name not in table:table[name]=digest(p)
    for p,h in m9['inputs'].items():
        add(W/p);assert inputs[p]==h,p
    for k in ['A0009-certificate.json','A0010_jetring.ll','A0010_jetllvm.dll','replay_A0010.py','A0006_benchmark.py','A0010-certificate-base.json','A0010-default-replay.json']:add(W/k)
    for p in W.glob('A0010*.py'):add(p)
    srcs=set(p.resolve() for p in W.glob('A0010*.py'))
    srcs.update([W/'replay_A0010.py',b/'replay_B1.py',b/'B6_quintic_seeds.py',b/'B6_fulltensor.py',
                 b/'B6_Q_pole.py',b/'B6_3111_result.py',b/'B6_joint_quotient.py',b/'B5_soft_dual_read.py'])
    for f in ('A0010-3210-all-lower-flag?.json','A0010-3210-GX-exchange-?.json','A0010-3330-reference-?.json',
              'A0010-contourcheck*.json','A0010-3330-rational-contacts-?.json','A0010-3210-rational-rows.json','A0010-Qcompact-control.json','A0010-collision-integer-control.json','A0010-collision-integer-nonzero.json','A0010-runtime.json','A0010-3210-collision-report-snapshot.json'):
        for p in W.glob(f):add(p,receipts)
    optional=['A0010-3330-rational-poles-0.json','A0010-attachment-replay.json','A0010-3210-collision-poles-Q.json','A0010-3210-collision-complete-Q.json']
    for k in optional:
        p=W/k
        if p.is_file():
            z=json.loads(p.read_bytes())
            if 'collision' in k:
                if len(z.get('summary',{}))==4 and ('finite' in z or 'regular' in z):add(p,receipts)
            elif 'poles' not in k or 'normalized' in z:add(p,receipts)
    cases=[]
    for level,names in [('fast','trace tree_row fiveplane graviton_soft longitudes twoflags residual Q3330 joint3111 symbolwalls tail_splitting collision collision_units flag_geometry replay_coverage'),
                        ('full','graviton_wall rank_one 3210_primitive quartics volumes modverify totalcontact cross thincheck gxwall wallshift fourfive topwall corners independent_cuts absolute middle_absolute')]:
        for n in names.split():
            script='A0010_'+n+'.py';out='A0010-'+n.replace('_','-')+'.json';add(W/out,receipts)
            cases.append([script,out,level])
    if (W/'A0010-snapshot-verify.json').is_file():
        add(W/'A0010-snapshot-verify.json',receipts)
        cases.append(['A0010_snapshot_verify.py','A0010-snapshot-verify.json','fast'])
    for n in ['inner_control','collision_control','collision_pole_sum','collision_sum']:
        out='A0010-'+n.replace('_','-')+'.json'
        if (W/out).is_file():
            add(W/out,receipts);cases.append(['A0010_'+n+'.py',out,'full'])
    for n in ['global-minor','3210-sectors','3210-normal','3210-row','3210-transpose','contact-normal','fock-project','matrix-final','joint-final','top-support','wallrow','graviton-lower','six28','sew','high-constant','boseplan','angular','angular-read']:
        add(W/('A0010-'+n+'.json'),receipts)
    for k in ('INSTR-A-0010.md',):add(W.parent/'inbox'/k)
    for k in (19,20,21,33,36,37,38):
        p=b.parent/'outbox'/f'NOTE-B-0005-{k}.md'
        if p.is_file():add(p)
    for k in range(1,15):add(b.parent/'outbox'/f'NOTE-B-0006-{k}.md')
    for p in (b/'B5-soft-3210-dual.json',b/'B5-soft-3210-read.md',b/'B1-certificate.json',
              b/'B6-3321-global-minor.json',b/'B6-3321-full-flag0.json',b/'B6-3321-GX-result-flag0.json',
              b/'B6-3321-wall-correction.json',b/'B6-3321-GX-fast-flag0.json',b/'B6-3321-coherent.json',
              b/'B6-joint-before-3111.json',b/'B6-3111-coherent.json',b/'B6-3111-wall.json'):add(p)
    for n in ('B6-one-origin-complete.json','B6-one-origin-hardonly.json','B6-hook-physical-compare.json'):
        if (b/n).is_file():add(b/n)
    for n in ('B6-all-minimal-modp.json','B6-lower-tail-normalization.json'):
        p=b/n
        if p.is_file():add(p)
    for n in ('B6-3111-all-flag0.json','B6-3111-result-flag0.json','B6-3111-full-flag0.json'):
        p=b/n
        if p.is_file():
            z=json.loads(p.read_bytes())
            if 'result' in n or len(z.get('summary',{}))==4:add(p)
    # Archive modules imported by the original six-body and rational wall engines.
    with redirect_stdout(StringIO()):
        import A0010_sew as s,A0010_fourfive
        sys.path.append(str(b));import B6_fulltensor,replay_B1 as B
    archive=Path(s.M.__file__).parent;formula=Path(s.M.m.BASE)
    for p in B.INPUTS:add(B.PUBLIC/p)
    for p in json.loads((b/'B1-certificate.json').read_bytes())['script_sha256']:add(b/p)
    roots=[W,b,archive,formula,space/'work/two-loop/chi9-seven']
    for n in ['five-gram-solution.json','five-final-injection.json','seven-actual-order3-pair-428.json']:add(archive/n)
    add(formula/'amplitude_formula.py');add(roots[-1]/'SEXTIC-HOMOGENEOUS-KERNEL.json')
    for m in tuple(sys.modules.values()):
        f=getattr(m,'__file__',None)
        if f:
            p=Path(f).resolve()
            if p.is_file() and p.suffix=='.py' and any(p.is_relative_to(r) for r in roots):srcs.add(p)
    visited=set()
    while srcs:
        p=srcs.pop().resolve()
        if p in visited:continue
        visited.add(p);add(p)
        tree=ast.parse(p.read_text('utf-8-sig'))
        for n in ast.walk(tree):
            mods=([v.name for v in n.names] if isinstance(n,ast.Import) else [n.module] if isinstance(n,ast.ImportFrom) and n.module else [])
            for m in mods:
                for root in [p.parent,*roots]:
                    q=root/(m.split('.')[0]+'.py')
                    if q.is_file():srcs.add(q.resolve());break
            if isinstance(n,ast.Constant) and isinstance(n.value,str) and n.value.endswith('.json') and '/' not in n.value and len(n.value)<145:
                name=n.value
                if name.startswith(('A0010','B6-')):continue
                for root in [p.parent,*roots]:
                    q=root/name
                    if q.is_file():add(q);break
    return dict(inputs=dict(sorted(inputs.items())),receipts=dict(sorted(receipts.items())),cases=cases)
if __name__=='__main__':
    m=build()
    if sys.argv[1:]==['--record']:
        controls();out=W/'A0010-certificate.json';tmp=out.with_suffix('.partial')
        tmp.write_text(json.dumps(m,indent=2)+'\n');tmp.replace(out)
    elif sys.argv[1:]:raise SystemExit('Use --record or no arguments')
    print(json.dumps({k:len(v) for k,v in m.items()}))

