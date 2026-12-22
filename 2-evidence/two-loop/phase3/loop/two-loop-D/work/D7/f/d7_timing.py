"""Track D, INSTR-D-0007: per-graph cost of the fused [P2P2] evaluator at a realistic batch size (Gram-realised points), and the
forecast for gauge1 (two CRT primes + 64-point verification per graph, as d6_gen.py).  Run: python3 -B d7_timing.py NPT [graph keys]"""
import sys, time, numpy as np
import d7_p2p2 as D
from d6_gram import gram_set, realize
NS = D.NS
H, ms = NS['case_H2']('gauge1'); G = NS['Grav'](1048573, H, ms)
npt = int(sys.argv[1]); keys = sys.argv[2:]
allg = {'%s|%s|%s' % g: g for g in NS['graphs']()}
tot = 0
for key in (keys or list(allg)):
    g = allg[key]; d = NS['degree'](NS['build'](g)[0]); idx = gram_set(d); pts = realize(idx[len(idx)//2:len(idx)//2 + npt], G.p)
    t0 = time.time(); D.fast_p2p2_fused(G, g, pts); dt = (time.time() - t0)/npt
    est = dt*len(idx)*2 + dt*64; tot += est
    print('%-12s deg %d points %5d  %.3f s/pt  -> %.0f s for two primes + verification' % (key, d, len(idx), dt, est), flush=True)
if not keys: print('gauge1 forecast: %.0f s = %.2f CPU-days' % (tot, tot/86400))
