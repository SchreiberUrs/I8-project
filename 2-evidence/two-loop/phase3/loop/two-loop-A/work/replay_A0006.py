"""Read-only track-A replay. --full also recomputes the large geometry kernels."""
from pathlib import Path
from hashlib import sha256
import argparse,ast,json,subprocess,sys

ROOT=Path(__file__).resolve().parents[1];W=ROOT/'work';B=ROOT.parent/'two-loop-B'
sys.path.insert(0,str(B/'work'))
from B5_overlap_hook import ARCH
from A0006_benchmark import controls
NORMAL='sparse evanescent_form seven_markings spin_defect physical_counts grade_counts low_symbol flavour_edge line_residue edge_probes edge_matrix detector trace_prune minimal checks hook_measure hard_form benchmark reachable dual_stencil schedule'.split()
LARGE='native_moments route_trials mixed_stream ninth primitive_cost'.split()
def md(p):return sha256(p.read_bytes()).hexdigest()
def manifest():
    p=set(W.glob('A0006_*.py'))|{W/'replay_A0006.py',W/'A0006-physical-read.md'}
    p.update(W/('A0006-'+s.replace('_','-')+'.json') for s in NORMAL+LARGE)
    p.update(W/s for s in ['A0005_pilot.py','A0005-rules.md','A0005-cuts.md','A0005-certificate.json','A0005-sources.json',
                                'A0004_vacuum.py','A0004_tensor.py','physical_gravitino_cut.py'])
    p.update((ROOT/'outbox').glob('NOTE-A-0006-*.md'))
    p.update(ROOT/'outbox'/f'REPORT-A-000{j}.md' for j in range(1,6))
    p.update([ROOT.parent/'PROTOCOL.md',ROOT/'inbox/INSTR-A-0006.md'])
    p.update(B/'outbox'/s for s in ['REPORT-B-0001.md','REPORT-B-0004.md','NOTE-B-0004-4.md',
                     *[f'NOTE-B-0005-{j}.md' for j in (1,2,3,4,5,6,7,8,9)]])
    p.update([B/'work/B4-seven-longitudinal.md',B/'work/B5_overlap_hook.py',B/'work/B5_overlap_replay.py'])
    n=ARCH.parents[2]/'i8u4/project/work/continuation-until-notice-2026-11-04'
    p.update([n/'internal-general-m-physical-normal-form.md',n/'internal-general-m-physical-check.json'])
    for prefix in ('020758','021559','022650','023058','025626','031908'):
        items=list((ARCH.parent/'outputs').glob('I8-order3-20261108-'+prefix+'Z-*.md'))
        assert len(items)==1;p.add(items[0])
    p.update([ARCH/'seven-exact-81-functional.json',ARCH/'seven-exact-target-8-1.json'])
    stack=[ARCH/'seven_noncartan_hooks.py',ARCH/'seven_exact_target_basis.py'];seen=set()
    while stack:
        z=stack.pop()
        if z in seen:continue
        seen.add(z);p.add(z)
        for node in ast.walk(ast.parse(z.read_text(encoding='utf-8-sig'))):
            if isinstance(node,ast.Import):names=[i.name for i in node.names]
            elif isinstance(node,ast.ImportFrom):names=[node.module or '']
            else:names=[]
            for name in names:
                q=ARCH/(name.split('.')[0]+'.py')
                if q.is_file() and q not in seen:stack.append(q)
            if isinstance(node,ast.Constant) and isinstance(node.value,str) and node.value.endswith('.json') and len(node.value)<160:
                q=ARCH/node.value
                if q.is_file():p.add(q)
    def key(q):
        if q.is_relative_to(ROOT):return 'track/'+q.relative_to(ROOT).as_posix()
        if q.is_relative_to(B):return 'track-B/'+q.relative_to(B).as_posix()
        if q.is_relative_to(ARCH.parent):return 'nov8/'+q.relative_to(ARCH.parent).as_posix()
        if q.is_relative_to(n):return 'normal-form/'+q.relative_to(n).as_posix()
        return 'loop/'+q.relative_to(ROOT.parent).as_posix()
    return {'sha256':{key(q):md(q) for q in sorted(p)},'normal':NORMAL,'long':LARGE}
def stable(z):
    if isinstance(z,list):return [stable(q) for q in z]
    if isinstance(z,dict):
        out={}
        for k,v in z.items():
            if k.endswith('_ns') or k in ('peak_RSS_bytes','peak_RSS','median','platform','cpu_count'):continue
            if k=='stages':v=[r[:3] for r in v]
            if k=='stage_log':v=[r[:2] for r in v]
            out[k]=stable(v)
        return out
    return z
def main():
    a=argparse.ArgumentParser()
    for k in ('manifest','hash-only','full','fast'):a.add_argument('--'+k,action='store_true')
    opt=a.parse_args();controls();m=manifest()
    if opt.manifest:print(json.dumps(m,indent=2));return
    assert m==json.loads((W/'A0006-certificate.json').read_bytes())
    print(f'PASS {len(m["sha256"])} input, mathematical source and receipt hashes',flush=True)
    if opt.hash_only:return
    fast=set('sparse evanescent_form seven_markings spin_defect flavour_edge line_residue edge_probes detector trace_prune minimal checks reachable schedule'.split())
    for s in NORMAL+(LARGE if opt.full else []):
        if opt.fast and s not in fast:continue
        controls();r=subprocess.run([sys.executable,'-X','utf8','-B',str(W/('A0006_'+s+'.py'))],
                                    cwd=ROOT,capture_output=True)
        if r.returncode:raise RuntimeError(s+': '+r.stderr.decode('utf-8','replace'))
        expected=json.loads((W/('A0006-'+s.replace('_','-')+'.json')).read_bytes())
        observed=json.loads(r.stdout)
        if s=='schedule':assert expected==observed
        else:assert stable(observed)==stable(expected),s
        print('PASS '+s,flush=True)
if __name__=='__main__':main()

