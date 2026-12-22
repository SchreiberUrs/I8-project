"""Recompute the actual contractions in the two 262-row screened rank witnesses.

Use A19's independently coded permutation sums on both rational reductions.
Only --record can write, and then only the track-B verification receipt.
"""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys

WORK = Path(__file__).resolve().parent
A = WORK.parents[1] / 'two-loop-A' / 'work'


def verify():
    probes = {}
    for prime in (1009,65537):
        controls = [(d/k).is_file() for d in (WORK.parent, WORK.parents[1]) for k in ('PAUSE','STOP')]
        if any(controls):
            raise RuntimeError('loop control active')
        ref = A / f'A0019-minor-replay-{prime}.json'
        expected = json.loads(ref.read_bytes())
        proc = subprocess.run([sys.executable,'-B',str(A/'A0019_minor_replay.py'),str(prime)],
                              cwd=WORK, capture_output=True, text=True, check=True)
        actual = json.loads(proc.stdout)
        assert actual['prime'] == expected['prime'] == prime
        assert actual['receipts'] == expected['receipts']
        probes[str(prime)] = {
            p:{'determinant':v['determinant'],'fresh_routed_contractions':len(v['checks']),
               'source_archive_sha256':v['sha256']} for p,v in actual['receipts'].items()}
        print(prime,sum(v['fresh_routed_contractions'] for v in probes[str(prime)].values()),
              'routed entries verified',flush=True)
    return {'actual_witnesses':probes,'replay_program_sha256':
            sha256((A/'A0019_minor_replay.py').read_bytes()).hexdigest()}


if __name__ == '__main__':
    cli = argparse.ArgumentParser()
    cli.add_argument('--record', action='store_true')
    args = cli.parse_args()
    result = verify()
    dest = WORK/'B15-witness-replay.json'
    if args.record and not dest.exists():
        with dest.open('xb') as stream:
            stream.write((json.dumps(result,sort_keys=True,indent=2)+'\n').encode())
    assert json.loads(dest.read_bytes()) == result

