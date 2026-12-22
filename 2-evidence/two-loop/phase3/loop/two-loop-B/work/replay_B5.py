"""Replay the B5 arithmetic in isolated interpreters; inputs are hashed in the receipt."""
from pathlib import Path
from hashlib import sha256
import argparse,os,sys,json,subprocess,runpy
HERE=Path(__file__).resolve().parent
TRACK=HERE.parent
MANIFEST=HERE/'B5-input-sha256.json'
ROOTS=(TRACK.parents[2],Path(__file__).resolve().parents[3]/'vendor'/'Codex')
def case(script,*args,expect='',legs=''):
    return script,args,expect,legs
GROUPS={
 'core':[
   case('B5_global_lower_witness',expect='lower-choice rank 1'),case('B5_global_representative'),
   case('B5_pure_cut_control',expect='496'),
   case('B5_merge_certificate',expect='determinant 778'),
   case('B5_soft_hard_merger',expect='49200'),
   case('B5_soft_sextic_helicity',expect='-72'),
   case('B5_soft_stabilizer_ce'),case('B5_soft_stabilizer_slots'),
   case('B5_soft_stabilizer_killing',expect='cohomology 1'),
   case('B5_soft_hard_section_replay',expect='outgoing (8, 350)'),
   case('B5_soft_hook_sections',expect='(6, 967)'),
   case('B5_soft_zero_hard_degree',expect='(7, 280)'),
   case('B5_soft_zero_sixplane',expect='104 104'),case('B5_soft_zero_regular',expect='(7, 78)'),
   case('B5_soft_mixed_exact','3321',expect='top 1 H 3')],
 'nonsoft':[case('B5_overlap_replay'),case('B5_eight_ranktwo_endpoint'),case('B5_eight_ranktwo_replay'),
            case('B5_soft_section_values'),case('B5_soft_section_line'),case('B5_mixed_soft_plane')],
 'gram':[case('B5_sixplane_replay')],
 'four-soft':[case('B5_soft_tate_rational'),case('B5_soft_dual_read'),
              *[case('B5_soft_other_sectors','one',legs=k) for k in ('mid,mid,mid,zero','large,small,small,small','large,mid,small,zero','large,large,zero,zero')],
              case('B5_soft_longitudinal'),case('B5_soft_mixed_exact','3222',expect='top 15 H 3')],
 'hardening':[case('B5_soft_three_top'),case('B5_soft_harden_top'),case('B5_soft_top_pair_crt')] }
GROUPS['new-corners']=[
    case('B5_soft_minimal_spectrum'),case('B5_soft_minimal_bose_char'),case('B5_soft_mixed_character'),
    case('B5_soft_pure_bockstein'),case('B5_soft_three_hard_sections'),case('B5_soft_longitudinal_probes'),
    case('B5_soft_higher_sections'),case('B5_one_soft_hook',expect='(90, 985)'),case('B5_one_soft_regular'),case('B5_soft_corner_exact'),case('B5_soft_killing_next'),
    case('B5_soft_3111_reads'),case('B5_soft_3321_reads'),case('B5_soft_stable_swap'),
    case('B5_soft_stable_bose','--cached',expect='[0, 1, 1]'),
    case('B5_soft_harden_mid','3321',expect='localized pairing rank 3'),
    case('B5_soft_harden_mid_exact')]
def digest(p):
    h=sha256()
    with p.open('rb') as f:
        while a:=f.read(1048576):h.update(a)
    return h.hexdigest()
def child(script,args):
    seen=set()
    def watch(event,data):
        if event!='open' or not isinstance(data[0],str):return
        p=Path(data[0])
        if not p.is_absolute():p=HERE/p
        if not any(p.is_relative_to(r) for r in ROOTS):return
        if p.suffix=='.pyc' and p.parent.name=='__pycache__':p=p.parent.parent/(p.name.split('.')[0]+'.py')
        if p.suffix.lower() in ('.py','.json','.npz','.npy','.md','.txt','.pyd','.dll'):seen.add(p)
    sys.addaudithook(watch)
    sys.argv=[str(HERE/(script+'.py')),*args]
    runpy.run_path(sys.argv[0],run_name='__main__')
    print('B5_INPUTS '+json.dumps(sorted(str(p) for p in seen if p.is_file())),flush=True)
def execute(group):
    paths=set()
    for script,args,expected,legs in GROUPS[group]:
        env=dict(os.environ);env.pop('I8_TATE_LEGS',None);env.pop('I8_TATE_PRIME',None)
        if legs:env['I8_TATE_LEGS']=legs
        cmd=[sys.executable,'-B','-u',str(Path(__file__).resolve()),'--child',script,*args]
        print('running',script,*args,legs,flush=True)
        sub=subprocess.run(cmd,env=env,cwd=HERE,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
        art=[]
        for row in sub.stdout.splitlines():
            if row.startswith('B5_INPUTS '):paths.update(map(Path,json.loads(row[10:])));continue
            art.append(row)
        if sub.returncode or expected not in '\n'.join(art):
            raise RuntimeError(f'{script} failed result check: '+ '\n'.join(art[-15:]))
        print('PASS',script,art[-1][:240] if art else '',flush=True)
    return paths
def inputs_base():
    paths={*HERE.glob('B5*'),HERE/'replay_B5.py',TRACK/'inbox'/'INSTR-B-0005.md',TRACK.parent/'PROTOCOL.md',
           *TRACK.joinpath('outbox').glob('NOTE-B-0005-*.md'),TRACK/'outbox'/'REPORT-B-0004.md',HERE/'B4-certificate.json'}
    paths.discard(MANIFEST)
    paths.discard(HERE/'B5-report-draft.md')
    paths.update((TRACK.parent/'two-loop-A'/'outbox').glob('NOTE-A-0010-*.md'))
    for r in json.loads((HERE/'B4-certificate.json').read_bytes())['input_sha256']:paths.add(Path(r))
    return {p for p in paths if p.is_file() and not p.name.startswith('B5-replay-inputs-')}
def main():
    if not __debug__:raise RuntimeError('assertions required')
    if sys.argv[1:2]==['--child']:
        child(sys.argv[2],sys.argv[3:]);return
    arg=argparse.ArgumentParser()
    arg.add_argument('group',nargs='?',default='core',choices=[*GROUPS,'all','hashes'])
    arg.add_argument('--record',action='store_true',help='update the arithmetic input manifest')
    a=arg.parse_args();saved=json.loads(MANIFEST.read_bytes()) if MANIFEST.exists() else {}
    if not a.record:
        if not saved:raise RuntimeError('missing input manifest')
        for name,h in saved.items():
            if digest(Path(name))!=h:raise RuntimeError('hash mismatch: '+name)
        print('verified',len(saved),'SHA256 input hashes',flush=True)
    seen=set()
    for group in (GROUPS if a.group=='all' else [] if a.group=='hashes' else [a.group]):
        seen.update(execute(group))
    if a.record:
        paths=inputs_base()|seen|set(map(Path,saved))
        found={str(p):digest(p) for p in sorted(paths) if p.is_file()}
        MANIFEST.write_text(json.dumps(found,indent=2)+'\n',encoding='utf-8')
        print('recorded',len(found),'SHA256 input hashes',flush=True)
if __name__=='__main__':main()




