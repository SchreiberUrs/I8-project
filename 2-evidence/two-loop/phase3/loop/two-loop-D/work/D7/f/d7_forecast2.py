"""Track D, INSTR-D-0007: gauge1 [P2P2] forecast with the time split into the compiled kernel (fused4) and everything else
(line construction, factor applications, contractions, grouping, packing; mostly numpy/Python).  The 'kernel only' column is a
measured lower bound for an implementation that moves the remaining stages to C.  Run: python3 -B d7_forecast2.py NPT"""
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
tot = 0; totk = 0
for r, members in rep.items():
    g = allg[r]; d = NS['degree'](NS['build'](g)[0]); idx = gram_set(d); pts = realize(idx[len(idx)//2:len(idx)//2 + npt], G.p)
    D.TIM.clear(); t0 = time.time(); D.fast_p2p2_fused(G, g, pts); dt = (time.time() - t0)/npt; dk = D.TIM['kernel']/npt
    n = len(members)*(2*len(idx) + 64); tot += n*dt; totk += n*dk
    print('%-12s (x%d) deg %d points %5d  total %.3f s/pt, kernel %.3f s/pt  -> %.0f s (kernel only %.0f s)' % (r, len(members), d, len(idx), dt, dk, n*dt, n*dk), flush=True)
print('gauge1 forecast, two primes + verification: %.0f s = %.2f CPU-days;  kernel only: %.0f s = %.2f CPU-days' % (tot, tot/86400, totk, totk/86400))
