"""Track D, INSTR-D-0007: forecast of a gauge1 [P2P2] generation with the fused evaluator. One representative graph per cost class is
timed at a batch of NPT Gram-realised points; every graph is charged (two CRT primes + 64 verification points) x its class time.
Run: python3 -B d7_forecast.py NPT"""
import sys, time, numpy as np
import d7_p2p2 as D
from d6_gram import gram_set, realize
NS = D.NS
H, ms = NS['case_H2']('gauge1'); G = NS['Grav'](1048573, H, ms); npt = int(sys.argv[1])
rep = {'A|B|None': ['A|A|(1, 2)', 'A|A|(2, 1)', 'A|B|None', 'B|A|None', 'B|B|(1, 2)', 'B|B|(2, 1)'],
       'A|C|None': ['A|C|None', 'B|C|None'], 'C|A|None': ['C|A|None', 'C|B|None'], 'C|C|(1, 2)': ['C|C|(1, 2)', 'C|C|(2, 1)'],
       'x|A|None': ['x|A|None', 'x|B|None', 'y|A|None', 'y|B|None', 'A|x|None', 'A|y|None', 'B|x|None', 'B|y|None'],
       'x|C|None': ['x|C|None', 'y|C|None'], 'C|x|None': ['C|x|None', 'C|y|None'], 'x|y|None': ['x|y|None', 'y|x|None']}
allg = {'%s|%s|%s' % g: g for g in NS['graphs']()}
assert sorted(sum(rep.values(), [])) == sorted(allg)
tot = 0
for r, members in rep.items():
    g = allg[r]; d = NS['degree'](NS['build'](g)[0]); idx = gram_set(d); pts = realize(idx[len(idx)//2:len(idx)//2 + npt], G.p)
    t0 = time.time(); D.fast_p2p2_fused(G, g, pts); dt = (time.time() - t0)/npt
    est = len(members)*(dt*len(idx)*2 + dt*64); tot += est
    print('%-12s (x%d) deg %d points %5d  %.3f s/pt  -> %.0f s' % (r, len(members), d, len(idx), dt, est), flush=True)
print('gauge1 forecast (two primes + verification): %.0f s = %.2f CPU-days' % (tot, tot/86400))
