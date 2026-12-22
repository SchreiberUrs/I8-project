"""Track D, INSTR-D-0006: timing of the [P1P2] tau index sums, v1 (index_sum_tau, used) vs v2 (index_sum_tau2, factor pre-application, exact but slower) vs auto. Run: python3 -B d6_timing_v1v2.py"""
import numpy as np, time, sys
import d6_fast as F
from d6_core import *
from d6_gram import gram_set, realize
H, ms = case_H2('gauge1'); G = Grav(1048573, H, ms)
idx = gram_set(8)[::7][:128]; pts = realize(idx, G.p)
F.fast_p1p2_tau(G, ('A','B',None), pts[:4])
for g in [('x','y',None),('A','C',None),('C','C',(1,2)),('A','B',None),('C','x',None),('A','A',(1,2))]:
    r={}
    for nm,f in [('v1',F.index_sum_tau),('v2',F.index_sum_tau2),('auto',F.index_sum_auto)]:
        t=time.time(); a=F.fast_p1p2_tau(G, g, pts, ISUM=f); r[nm]=(time.time()-t)/len(pts)
    print('%s|%s|%s' % g, ' '.join('%s %.4f' % kv for kv in r.items()), flush=True)
