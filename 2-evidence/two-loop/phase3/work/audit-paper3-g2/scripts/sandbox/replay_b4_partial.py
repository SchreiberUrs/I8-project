"""Partial replay of B4 (auditor sandbox). Archive inputs from I8-all-order-handoff-20261110.zip."""
import sys, json, time
from pathlib import Path
B = Path.home()/'sbx/loop/two-loop-B/work'; GX = Path.home()/'sbx/gx/research/work'
sys.path[:0] = [str(B), str(GX)]
out = {}
t = time.time()
import B4_four as four, B4_five as five
p4 = four.main(); p5 = five.main()
out['four'] = p4; out['five'] = p5; out['t45'] = time.time() - t
import B4_six_fibre_exact as exact
out['six_fibre_exact'] = exact.main()
import B4_six_chirality as C
import numpy as np
recs, waves, blocks, n, small, G = C.setup()
frames = json.loads((GX/'four-flag-trace-certificate.json').read_bytes())['fixtures']
eq = [C.parity_rows(recs, waves, blocks, n, frames)]
eq += C.evaluate(recs, blocks, n, [C.high_test(waves, small, G, 0)], frames)
eq += C.soft_eval(recs, blocks, n, C.soft_tests(waves, small, 0))
P = C.P
def rank_mod(A):
    _, col, row = C.M.rr(A, P); return len(col)
out['six_compat_ranks'] = [rank_mod(np.vstack(eq[:j])) for j in (1, 2, 3)]
out['n_columns'] = int(n)
from B4_six_spherical import spherical
flags = json.loads((GX/'five-jet-flag-bounds.json').read_bytes())
out['spherical'] = [[sum(x['dimension']*spherical(x['a'], x['b'], l) for x in row['types']) for l in range(9)] for row in flags]
import B4_seven_endpoint as seven
out['seven'] = seven.main(rebuild=True)
out['seconds'] = time.time() - t
print(json.dumps(out, default=str))
