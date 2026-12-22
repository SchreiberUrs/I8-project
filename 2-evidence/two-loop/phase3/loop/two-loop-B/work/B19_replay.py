"""Authenticate this instruction or replay its independent physical, background and pricing calculations."""
import argparse
from hashlib import file_digest,sha256
import json
import os
from pathlib import Path
import subprocess
import sys
from B19_scratch import scratch
from time import perf_counter

WORK=Path(__file__).resolve().parent
TRACK=WORK.parent
LOOP=TRACK.parent
AT=LOOP/'two-loop-A'
MAN=WORK/'B19-manifest.json'
INPUTS=WORK/'B19-replay-inputs.json'
VER=WORK/'B19-verification.json'
FROZEN={
    WORK/'B10-manifest.json':'4062972f3f5acdc2861021f93c40b9ceef7478f3a044821c623c5d2b47ad9d6d',
    WORK/'B18-manifest.json':'7bf2ab4a196a82bc87f04f45a3361dcec0da76e0c638512837e05ace2549148c',
    AT/'work/A0020-manifest.json':'6acedf6bf5bcc5a3daac38729de17622c5ee42c129f9d395bc59a031f5124d17',
    AT/'work/A0021-manifest.json':'5776bc1e448e58596c6aea81a40643c6b81e3ad69285ff63f06d18897a45302a',
}


def check_controls():
    if any((p/n).is_file() for n in ('STOP','PAUSE') for p in (TRACK,LOOP)):
        raise SystemExit('Loop control file present.')


def digest(p):
    with p.open('rb') as f:return file_digest(f,'sha256').hexdigest()


def key(p):
    return os.path.relpath(p,TRACK).replace('\\','/')


def jobs():
    groups={
        'geometry':[(n,) for n in ('sites','curves','form_vacua','form_trees')],
        'pauli':[('pauli_data',),('run_pauli','4'),('run_pauli','4','--density'),
                 ('run_pauli','8'),('pauli_sew',),('pauli_check',)],
        'upper':[(n,) for n in ('upper_pairs','upper_ghost','upper_zero','upper_jet',
                                'upper_price','upper_charges','upper_axes')],
        'background':[(n,) for n in ('fibre_sew','background_price','jet_sew','compact_price',
                                     'lower_ghost','ghost_uv','low_tail')],
        'trees':[('torus_trees',chart,str(d)) for chart in ('metric','mixed','form') for d in (1,2,3)],
        'flow':[('flux_flow','0,9,0','--comparison'),('hard_flow','form','0,9,0','--comparison'),
                ('hard_flow','mixed','3,2,4','2,7,0','--comparison')],
        'price':[('price','metric'),('price','form'),('torus_price','metric,mixed,form'),
                 ('torus_price','metric,mixed,form','--final'),('graph_forecast',),('audit',),('a22_inputs',),('frontier',),('dressed_price',),('delivery',),('transfer',)],
    }
    return {k:[('B19_'+x[0]+'.py',*x[1:],'--verify') for x in rows] for k,rows in groups.items()}


def produce(path,body):
    if path.exists():
        assert json.loads(path.read_bytes())==body,path.name
    else:path.write_bytes((json.dumps(body,indent=2,sort_keys=True)+'\n').encode())


def inventory():
    extra=set(TRACK/r for r in json.loads(INPUTS.read_bytes()))
    for q in WORK.glob('B19*'):
        if q.is_file() and q.suffix in {'.py','.cs','.json','.npz','.gz','.zip'}:extra.add(q)
    # An exploratory, superseded two-chart cost. Published stages have their own replay jobs.
    extra.difference_update({MAN,VER,WORK/'B19-torus-price-metric-form.json'})
    extra.update((TRACK/'outbox').glob('NOTE-B-0019-*.md'))
    extra.update({TRACK/'inbox/INSTR-B-0019.md',TRACK/'outbox/REPORT-B-0018.md',TRACK/'outbox/REPORT-B-0010.md',
                  WORK/'B19-protocol-snapshot.md',AT/'outbox/REPORT-A-0020.md',AT/'outbox/REPORT-A-0021.md',
                  LOOP.parent/'backups/public-20261120-openchi9/CLAIMS.yaml',AT/'work/A0020Weights.cs',AT/'work/A0021-verification.json',WORK/'B10_heat_price.py',
                  AT/'outbox/NOTE-A-0022-1.md',AT/'outbox/NOTE-A-0022-2.md',AT/'outbox/NOTE-A-0022-3.md'})
    extra.update((AT/'outbox').glob('NOTE-A-0021-*.md'));extra.update(FROZEN)
    return dict(sorted((key(p),digest(p)) for p in extra))


def check():
    check_controls();manifest=json.loads(MAN.read_bytes())
    for name,d in manifest.items():assert digest(TRACK/name)==d,name
    for path,d in FROZEN.items():assert digest(path)==d,path.name
    targets={}
    # Controllers added two track-directory listings between these sealed snapshots.
    protocol=LOOP/'PROTOCOL.md';lines=(WORK/'B19-protocol-snapshot.md').read_bytes().splitlines(True)
    editions={sha256(b''.join(line for line in lines if not any(line.lstrip().startswith(tag) for tag in tags))).hexdigest()
              for tags in [(),(b'two-loop-D/',),(b'two-loop-C/',b'two-loop-D/')]}
    for p,base in [(WORK/'B18-manifest.json',TRACK),(AT/'work/A0020-manifest.json',AT),
                   (AT/'work/A0021-manifest.json',AT)]:
        for name,d in json.loads(p.read_bytes()).items():
            fp=(base/name).resolve()
            if fp==protocol:
                assert d in editions,p.name
                continue
            assert fp not in targets or targets[fp]==d,fp
            targets[fp]=d
    original_claims=LOOP.parent.parent/'I8/2-evidence/CLAIMS.yaml'
    for p,d in targets.items():
        if p==original_claims and digest(p)!=d:
            # The controller's 08:20Z release correction retains the prior manifest as a backup.
            assert digest(LOOP.parent/'backups/public-20261120-openchi9/CLAIMS.yaml')==d
        else:assert digest(p)==d,str(p)
    from B19_audit import calculations
    assert json.loads(json.dumps(calculations()))==json.loads((WORK/'B19-audit.json').read_bytes())
    cross=json.loads((WORK/'B19-hard-frontier.json').read_bytes())
    assert cross['support']==sum(cross['rank_budgets'])==3192042
    assert cross['old_frontier_rows_reconstructed']==500 and cross['matched_three_axis_controls']>0
    assert cross['supplied_angular_graph_price']<cross['frozen_A22_prices']
    dressed=json.loads((WORK/'B19-dressed-price.json').read_bytes())
    delivered=json.loads((WORK/'B19-delivery-price.json').read_bytes())
    assert dressed['graph_worker_seconds']<cross['supplied_angular_graph_price']
    assert dressed['lower']==sum(r['rows']*r['whole_per_row'] for r in dressed['rank_details'])
    assert dressed['unique_new_vertex_screens']==len(dressed['census'])
    assert delivered['models']['supplied']['seconds']<=dressed['graph_worker_seconds']+10
    latest=json.loads((WORK/'B19-weighted-transfer.json').read_bytes())
    assert latest['support']==2746742
    for m in latest['models'].values():
        assert sum(r['rows'] for r in m['steps'])==latest['support'] and m['seconds']<=m['old_seconds']+8
    print('Authenticated',len(manifest),'track-B files and',len(targets),'distinct prior scientific or project files, plus the historical protocol editions.',flush=True)
    return len(manifest),len(targets)


def batch(group,record=False):
    groups=jobs()
    tasks=[(g,row) for g,cmds in groups.items() if group=='full' or g==group for row in cmds]
    assert tasks
    observed=set();times=[]
    with scratch('check-reads-') as tmp:
        tmp=Path(tmp)
        for j,(family,row) in enumerate(tasks):
            check_controls()
            out=tmp/(str(j)+'.json');cmd=[sys.executable,'-X','utf8','-B',str(WORK/'B19_trace_reads.py'),str(out),*row]
            t=perf_counter();print('BEGIN',j+1,'of',len(tasks),*row,flush=True)
            with subprocess.Popen(cmd,cwd=WORK) as child:
                while True:
                    try:ret=child.wait(timeout=15);break
                    except subprocess.TimeoutExpired:
                        try:check_controls()
                        except SystemExit:
                            child.terminate();child.wait();raise
            assert ret==0,row
            times.append(dict(group=family,command=list(row),elapsed_seconds=round(perf_counter()-t,3)))
            observed.update(json.loads(out.read_bytes()))
            print('PASS',j+1,'of',len(tasks),times[-1]['elapsed_seconds'],flush=True)
    known=sorted(observed)
    if record:
        produce(INPUTS,known)
        produce(MAN,inventory())
    elif group=='full':
        assert known==json.loads(INPUTS.read_bytes()),'scientific inputs changed'
    return times


def main():
    if not __debug__:raise RuntimeError('Enable Python assertions.')
    p=argparse.ArgumentParser()
    p.add_argument('mode',nargs='?',default='check',choices=['check','first','full',*jobs()])
    opt=p.parse_args().mode
    check_controls()
    if opt=='first':
        times=batch('full',True)
        count,targets=check()
        if not VER.exists():
            receipt=dict(manifest_sha256=digest(MAN),pinned_input_and_artifact_files=count,
                         distinct_authenticated_prior_files=targets,passed_commands=len(times),
                         sequential_child_wall_seconds=round(sum(x['elapsed_seconds'] for x in times),3),
                         commands=times,python=sys.version)
            produce(VER,receipt)
    else:
        count,tar=check()
        if opt!='check':
            times=batch(opt)
            check()
        if VER.exists():
            doc=json.loads(VER.read_bytes());assert doc['manifest_sha256']==digest(MAN)
            assert doc['passed_commands']==sum(map(len,jobs().values()))
    print('B19 SHA-256',digest(MAN),flush=True)


if __name__=='__main__':
    main()
