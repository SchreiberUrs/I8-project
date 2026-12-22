"""Track D, INSTR-D-0007: helper to evaluate a tail range of the Gram points of one graph mod one prime on a free core
(values written to a separate file; merged into the generator's checkpoint afterwards by d7_tail_merge).
Run: python3 -B d7_tail.py CASE 'KEY' P I0 I1"""
import sys, numpy as np, time
import d7_p2p2 as D
from d6_gram import gram_set, realize
NS = D.NS
case, key, p, i0, i1 = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
H, ms = NS['case_H2'](case); G = NS['Grav'](p, H, ms)
allg = {'%s|%s|%s' % g: g for g in NS['graphs']()}; g = allg[key]
d = NS['degree'](NS['build'](g)[0]); idx = gram_set(d); P = realize(idx, p)
vals = np.zeros(i1 - i0, dtype=np.int64); fn = f'd7_tail_{key.replace("|", "_").replace(" ", "")}_{p}_{i0}_{i1}.npz'
for j in range(i0, i1):
    vals[j - i0] = D.fast_p2p2_fused(G, g, P[j:j + 1])[0]
    if (j - i0) % 100 == 0: np.savez(fn, vals=vals, done=j - i0 + 1)
np.savez(fn, vals=vals, done=i1 - i0); print('tail done', key, p, i0, i1, time.strftime('%H:%M:%S'), flush=True)
