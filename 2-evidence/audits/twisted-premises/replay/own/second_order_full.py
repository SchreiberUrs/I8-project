"""Second order, one-form block, WITHOUT positivity (one form, six vectors, m=15; B's 770-dim space)."""
import sys, time, json, numpy as np
sys.path.insert(0,'/home/claude/audit')
import e5, cochains as C
prime = int(sys.argv[1]) if len(sys.argv) > 1 else 2147483647
e5.set_prime(prime); P = e5.P
import o2lib as L
C.SampledBlock.progress = False
rng = np.random.default_rng(9090 + prime % 97)
t0 = time.time(); res = {'prime': P}
b = C.SampledBlock(1, 6, 15, positive=False, rng=rng, n0=820, batch=300, seed=2001, stall=2500)
res['dim_full'] = b.dim; res['sampled'] = b.n_sampled; res['last_increase_at'] = b.last_inc
print(res, round(time.time()-t0), flush=True)
mc = C.MultiCochain([b])
NP = b.dim + 60
pts = e5.random_points(rng, e5.canon_types(1, 7), NP)
A = C.d_eval_multi(mc, pts, 'V').T
rA = C.nmod_rank(A); res['rank_deltaV'] = rA; res['deltaV_cocycles'] = b.dim - rA
print(res, round(time.time()-t0), flush=True)
srcs = {'c4,c4': L.O2('c4','c4',pts), 'c2^2,c2^2': L.O2('c2^2','c2^2',pts),
        'mixed': (L.O2('c4','c2^2',pts) + L.O2('c2^2','c4',pts)) % P}
for k, v in srcs.items():
    res['in_image[' + k + ']'] = C.nmod_rank(np.hstack([A, v[:, None]])) == rA
res['rank_with_both_controls'] = C.nmod_rank(np.hstack([A, srcs['c2^2,c2^2'][:, None], srcs['mixed'][:, None]]))
# gauge parameters (one form, five vectors, m=14) and coboundaries
g = C.SampledBlock(1, 5, 14, positive=False, rng=rng, n0=80, batch=300, seed=2002, stall=2000)
res['gauge_dim'] = g.dim
pts7 = e5.random_points(rng, e5.canon_types(1, 6), b.dim + 40)
G = C.d_eval_multi(C.MultiCochain([g]), pts7, 'V').T
res['rank_deltaV_gauge'] = C.nmod_rank(G)
res['H_deltaV_seven_legs_one_form'] = b.dim - rA - res['rank_deltaV_gauge']
res['seconds'] = round(time.time() - t0, 1)
print(json.dumps(res, indent=1))
json.dump(res, open('/home/claude/audit/out/second_order_full_p%d.json' % P, 'w'), indent=1)
