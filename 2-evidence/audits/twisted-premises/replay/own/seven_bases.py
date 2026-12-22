"""Positive seven-leg cochain spaces (sampled generators; exhaustive enumeration infeasible: >1e7 generators)."""
import sys, time, pickle, numpy as np
sys.path.insert(0,'/home/claude/audit')
import e5, cochains as C
prime = int(sys.argv[1]) if len(sys.argv) > 1 else 2147483647
which = [int(a) for a in sys.argv[2].split(',')] if len(sys.argv) > 2 else [1,3,5,7]
e5.set_prime(prime)
rng = np.random.default_rng(31 + prime % 1000)
spec = {1: (1,6,15,100), 3: (3,4,16,640), 5: (5,2,17,560), 7: (7,0,18,60)}
for a in which:
    nF, nV, m, n0 = spec[a]
    t = time.time()
    b = C.SampledBlock(nF, nV, m, positive=True, rng=rng, n0=n0, batch=200, seed=1000 + a)
    print('  F%d done in %.0f s' % (a, time.time() - t), flush=True)
    pickle.dump({'nF': nF, 'nV': nV, 'm': m, 'basis': b.basis, 'dim': b.dim, 'sampled': b.n_sampled,
                 'last_inc': b.last_inc, 'prime': e5.P}, open('/home/claude/audit/out/pos7_F%d_p%d.pkl' % (a, e5.P), 'wb'))
