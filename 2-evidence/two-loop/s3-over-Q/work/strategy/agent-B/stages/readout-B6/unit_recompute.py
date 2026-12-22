#!/usr/bin/env python3
"""unit_recompute.py -- agent B (sixth session, B6): one S3 work unit of package 1.0 recomputed in pieces, because a shell call
here ends after 180 s and a unit takes up to 6 minutes without a checkpoint.  The package is imported from the copy pkg/
(the frozen package is not touched); the arithmetic is the package's own (placements, s3_placement); only the loop over the
placements of the unit is cut into calls with a stage file.
Usage: unit_recompute.py <shape index> <assignment index> <chunk> <budget s> [reference .npz]
The finished unit is written to OUT-B6/ under the package's file name and compared with the reference (sums, placements, numerators)."""
import sys, os, time, pickle
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, 'pkg'))
os.chdir(os.path.join(HERE, 'pkg'))
import i8theta as T
t0 = time.time()
si, ai, c, budget = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4])
ref = sys.argv[5] if len(sys.argv) > 5 else None
name = os.path.join(HERE, 'OUT-B6', 's3_%d_%04d_%03d.npz' % (si, ai, c)); st = name + '.stage'
shape = T.SHAPES[si]; pls = T.placements(si, ai, c)
if not os.path.exists(name):
    S = pickle.load(open(st, 'rb')) if os.path.exists(st) else {'next': 0, 'tot': np.zeros((2, 262), dtype=np.int64), 'nnum': 0, 'seconds': 0.0}
    mucache = {}
    while S['next'] < len(pls) and time.time() - t0 < budget:
        r, k = T.s3_placement(shape, pls[S['next']], mucache)
        S['tot'] = (S['tot'] + r) % T.P; S['nnum'] += k; S['next'] += 1
    S['seconds'] += time.time() - t0
    pickle.dump(S, open(st + '.tmp', 'wb')); os.replace(st + '.tmp', st)
    if S['next'] < len(pls):
        print('# unit_recompute.py', si, ai, c, ': %d of %d placements done, %.0f s so far' % (S['next'], len(pls), S['seconds'])); sys.exit(0)
    np.savez(name + '.tmp.npz', sums=S['tot'], placements=len(pls), numerators=S['nnum'], seconds=S['seconds'], prime=T.P); os.replace(name + '.tmp.npz', name)
z = np.load(name)
msg = '# unit_recompute.py %d %d %d : finished, %d placements, %d numerators, %.0f s, package version %s' % (si, ai, c, int(z['placements']), int(z['numerators']), float(z['seconds']), T.VERSION)
if ref:
    y = np.load(ref)
    same = bool((z['sums'] % T.P == y['sums'] % T.P).all()) and int(z['placements']) == int(y['placements']) and int(z['numerators']) == int(y['numerators']) and int(y['prime']) == T.P
    msg += ' ; EQUAL to the reference %s: %s (non-zero sums: %d of 524)' % (os.path.basename(ref), same, int((y['sums'] % T.P != 0).sum()))
print(msg)
