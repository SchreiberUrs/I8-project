"""Authenticate the track-B audit, or regenerate each scientific receipt in sequence."""
import argparse
from hashlib import file_digest
import json
import os
from pathlib import Path
import subprocess
import sys

WORK=Path(__file__).resolve().parent
TRACK=WORK.parent
LOOP=TRACK.parent
A=LOOP/'two-loop-A'
PUBLIC=LOOP.parent.parent/'I8'
MANIFEST=WORK/'B18-manifest.json'


def hashfile(p):
    with p.open('rb') as f:
        return file_digest(f,'sha256').hexdigest()


def pathkey(p):
    return os.path.relpath(p,TRACK).replace('\\','/')


def check_controls():
    if any((p/name).is_file() for p in (TRACK,LOOP) for name in ('STOP','PAUSE')):
        raise SystemExit('Loop control file present.')


def inventory():
    paths=set(WORK.glob('B18_*.py'))|set(WORK.glob('B18-*.md'))|set(WORK.glob('B18-*.json'))
    paths.discard(MANIFEST)
    paths.add(WORK/'B18Cross.cs')
    paths.add(TRACK/'inbox/INSTR-B-0018.md')
    paths.update((TRACK/'outbox').glob('NOTE-B-0018-*.md'))
    paths.add(LOOP/'PROTOCOL.md')
    for name in ('REPORT-B-0001','REPORT-B-0004','NOTE-B-0004-2','NOTE-B-0006-3',
                 'REPORT-B-0009','NOTE-B-0009-32','NOTE-B-0009-34','REPORT-B-0015','REPORT-B-0017'):
        paths.add(TRACK/'outbox'/(name+'.md'))
    for name in ('B1-certificate.json','superspace_rank.py','B14_four_vacua.py',
                 'B15_low_stationary.py','B15-low-stationary.json','B15-SHA256SUMS.txt',
                 'B9-quintic-gram.json','B9-quintic-gram-recheck.json','B9-quintic-all.json'):
        paths.add(WORK/name)
    for name in ('REPORT-A-0012','NOTE-A-0012-22','REPORT-A-0019','NOTE-A-0019-13','NOTE-A-0019-14',
                 'NOTE-A-0019-15','REPORT-A-0020',*('NOTE-A-0020-'+str(j) for j in range(1,13))):
        paths.add(A/'outbox'/(name+'.md'))
    for name in ('A0020-manifest.json','A0020-literature.json','A0020-closed-caps.json',
                 'A0020-angular-factors.json','A0020-spin-factors.json','A0020-parity.json',
                 'A0020-label-parity.json','A0020-gale-characters.json','A0020-crossing-table.txt',
                 'A0020-cayley.json','A0020-cayley-tensor.json','A0019-upper-tensor.json',
                 'A0019-normal-vacua.json','A0012-onepoint-contact.json','A0012-graph-adjoint.json'):
        paths.add(A/'work'/name)
    for name in ('1-papers/src/order-two/main.tex','1-papers/src/order-two/appendices/first-order.tex',
                 '2-evidence/CLAIMS.yaml','2-evidence/provenance/collab/certificates/order3-diagnostics/ordinary-transfer/D9-ordinary-ten-wave.zip',
                 '2-evidence/provenance/collab/certificates/order3-centered-separation/order3-centered-separation.zip'):
        paths.add(PUBLIC/name)
    return {pathkey(p):hashfile(p) for p in sorted(paths)}


def checked_files():
    manifest=json.loads(MANIFEST.read_bytes())
    for name,digest in manifest.items():
        assert hashfile(TRACK/name)==digest,name
    published=A/'work/A0020-manifest.json'
    assert hashfile(published)=='6acedf6bf5bcc5a3daac38729de17622c5ee42c129f9d395bc59a031f5124d17'
    src=json.loads(published.read_bytes())
    for name,digest in src.items():
        assert hashfile(A/name)==digest,name
    def read(name):
        return json.loads((WORK/name).read_bytes())
    nine=read('B18-capacity-nine.json');eight=read('B18-capacity-eight.json')
    upper=read('B18-upper.json');low=read('B18-low.json')
    assert list(nine['capacities'].values())==[2,7,214,4629,137062,3291078]
    assert list(eight['capacities'].values())==[0,5,188,9738,473230,16151014]
    assert 1+sum(nine['capacities'].values())==nine['charged_support']==3432993
    assert sum(eight['capacities'].values())==16634175
    assert upper['rational_reconstructed']=='3/1408' and upper['price']==2749824
    assert upper['proper_channels_proved_nonzero_over_Q']==501*31*12
    assert sum(nine['capacities'].values())+1+upper['price']==6182817
    assert low['ambient_quartic_kernel_refinement_total']==6182815
    assert read('B18-geometry.json')['first_and_second_exact_normal_derivative_ranks']==[7,7]
    assert read('B18-flag-enumeration.json')['boundary_Bott_terms_checked']==21709
    assert read('B18-audit.json')['crossed_label_audit']['published_raw_entries']==18453
    print(f'Authenticated {len(manifest)} B18 inventory files and {len(src)} A20 target files.',flush=True)


def main():
    if not __debug__:
        raise RuntimeError('Use ordinary Python with assertions enabled.')
    parser=argparse.ArgumentParser()
    parser.add_argument('action',choices=['seal','check','full'],nargs='?',default='check')
    action=parser.parse_args().action
    check_controls()
    if action=='seal':
        fresh=inventory()
        if MANIFEST.exists():
            assert json.loads(MANIFEST.read_bytes())==fresh,'sealed input changed'
        else:
            MANIFEST.write_bytes((json.dumps(fresh,sort_keys=True,indent=2)+'\n').encode())
    checked_files()
    if action=='full':
        jobs=[('B18_flags.py',),('B18_crossing.py',),('B18_characters.py',),
              ('B18_angular.py',),('B18_label_parity.py',),('B18_capacity.py',),
              ('B18_capacity.py','--angular'),('B18_geometry.py',),('B18_low.py',),
              ('B18_upper.py',),('B18_audit.py',)]
        for name,*opts in jobs:
            check_controls()
            subprocess.run([sys.executable,'-B',str(WORK/name),'--verify',*opts],cwd=WORK,check=True)
        checked_files()
        print('All eleven scientific replays passed.',flush=True)
    print('B18 manifest',hashfile(MANIFEST),flush=True)


if __name__=='__main__':
    main()

