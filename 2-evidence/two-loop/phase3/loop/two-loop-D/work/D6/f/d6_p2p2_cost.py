"""Track D, INSTR-D-0006: cost model for generating [P2P2] with the reference 4-index evaluator (d6_p2p2.py):
C-kernel term pairs per graph (from d6_fast._terms) x Gram-space points per graph (d6_gram) x measured seconds per pair-point.
Run: python3 -B d6_p2p2_cost.py SECONDS_PER_PAIR_POINT"""
import sys, numpy as np
import d6_fast as F
from d6_gram import gram_set
NS = F.__dict__; spp = float(sys.argv[1])
H, ms = NS['case_H2']('gauge1'); G = NS['Grav'](1048573, H, ms)
tot = 0; rows = []
for g in NS['graphs']():
    ins, segA, segB, segC = NS['build'](g); pts = np.zeros((1, 9), dtype=np.int64); pts[0, 6] = 1
    mom = NS['kin'](pts, NS['family_map'](segA + segB + segC))
    xo, yo = F._terms(G, mom, ins, segC, ins['x'][0] if ins['x'] else None, ins['y'][0] if ins['y'] else None, 1)
    pairs = sum(len(L)*len(R) for L, _, _ in xo for R, _, _ in yo); d = NS['degree'](ins); n = len(gram_set(d))
    rows.append(('%s|%s|%s' % g, d, n, pairs, n*pairs*spp)); tot += n*pairs*spp
for r in rows: print('%-12s deg %d points %5d term pairs %3d  est. %.0f s per prime' % r)
print('total per prime: %.0f s = %.1f CPU-h;  two primes + verification: %.1f CPU-days' % (tot, tot/3600, 2.02*tot/86400))
