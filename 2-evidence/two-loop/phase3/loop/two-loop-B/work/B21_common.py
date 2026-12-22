"""Shared conventions for one rank-six CJS timing. All outputs belong to track B."""
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import json
import os
import sys
from time import perf_counter, process_time

WORK = Path(__file__).resolve().parent
TRACK = WORK.parent
LOOP = TRACK.parent
AW = LOOP / 'two-loop-A' / 'work'
# Each linear algebra process uses one worker.
for name in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','BLIS_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[name] = '1'
sys.path.append(str(AW))
import physical_gravitino_cut
import A0013_angular_transfer


def controls():
    for root in (LOOP,TRACK):
        for flag in ('STOP','PAUSE'):
            if (root/flag).is_file():
                raise SystemExit(flag)


# The borrowed pure mathematical functions operate on B's instruction and switches.
A0013_angular_transfer.controls = controls


def record(name, result, verify=False):
    target = WORK / ('B21-'+name+'.json')
    raw = (json.dumps(result, indent=2, sort_keys=True)+'\n').encode()
    if verify or target.exists():
        assert json.loads(raw) == json.loads(target.read_bytes()), target.name
    else:
        with target.open('xb') as out:
            out.write(raw)
    return sha256(target.read_bytes()).hexdigest()


def timing(name, values, verify):
    print(json.dumps({'stage':name,**values}),flush=True)
    if not verify:
        target = WORK / ('B21-time-'+name+'.json')
        if not target.exists():
            with target.open('x',encoding='utf8') as out:
                json.dump(values,out,indent=2,sort_keys=True)
                out.write('\n')

