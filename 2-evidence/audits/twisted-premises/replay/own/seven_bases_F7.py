import sys, time, pickle, numpy as np
sys.path.insert(0,'/home/claude/audit')
import e5, cochains as C
prime = int(sys.argv[1]) if len(sys.argv) > 1 else 2147483647
stall = int(sys.argv[2]) if len(sys.argv) > 2 else 400
e5.set_prime(prime)
rng = np.random.default_rng(37 + prime % 1000)
t = time.time()
b = C.SampledBlock(7, 0, 18, positive=True, rng=rng, n0=60, batch=50, seed=1007, stall=stall)
print('  F7 done in %.0f s' % (time.time() - t), flush=True)
pickle.dump({'nF': 7, 'nV': 0, 'm': 18, 'basis': b.basis, 'dim': b.dim, 'sampled': b.n_sampled,
             'last_inc': b.last_inc, 'prime': e5.P}, open('/home/claude/audit/out/pos7_F7_p%d.pkl' % e5.P, 'wb'))
