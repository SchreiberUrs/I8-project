"""First order at the weight of R^4 (5 legs, w = m - a/2 = 7.5): own computation."""
import sys, time, json, numpy as np
sys.path.insert(0,'/home/claude/audit')
import e5, cochains as C
prime = int(sys.argv[1]) if len(sys.argv) > 1 else 2147483647
e5.set_prime(prime); P = e5.P
rng = np.random.default_rng(int(sys.argv[2]) if len(sys.argv) > 2 else 777)
t0 = time.time()
res = {'prime': P}
g1 = C.Block(1,3,7,rng=rng); g3 = C.Block(3,1,8,rng=rng)
res['gauge_dims'] = [g1.dim, g3.dim]
b1 = C.Block(1,4,8,rng=rng); b3 = C.Block(3,2,9,rng=rng); b5 = C.Block(5,0,10,rng=rng)
res['dims'] = [b1.dim, b3.dim, b5.dim]
mc = C.MultiCochain([b1, b3, b5])
D = C.d_matrix(mc, 6, [1,3,5], rng, 30)
Dz = C.d_matrix(mc, 6, [0,2,4,6], rng, 5)
res['rank_delta'] = C.nmod_rank(D); res['delta_on_even_formcounts_zero'] = bool(np.all(Dz==0))
K = C.nullspace(D)
res['kernel_dim'] = K.shape[0]
print(res, flush=True)
# delta_V alone on the one-form block
DV1 = C.d_matrix(C.MultiCochain([b1]), 6, [1], rng, 30, which='V')
res['rank_deltaV_block1'] = C.nmod_rank(DV1)
# candidates in the one-form block
def det5rows(*vs):
    return e5.det5(np.stack(vs, axis=-2))
def E4(pts):
    h = pts['h']; p = pts['p']
    M = np.zeros(h.shape[:1] + (4,4), dtype=np.int64)
    for a in range(4):
        for b in range(4):
            M[:, a, b] = e5.dot(h[:, 1+a], p[:, 1+b])
    # 4x4 det via expansion
    import itertools
    out = np.zeros(h.shape[0], dtype=np.int64)
    for perm in itertools.permutations(range(4)):
        s = e5._perm_sign(perm); t = np.ones(h.shape[0], dtype=np.int64)
        for r in range(4): t = t * M[:, r, perm[r]] % P
        out = (out + (t if s > 0 else P - t)) % P
    return out
def C2sq(pts):
    h = pts['h']; p = pts['p']
    T = lambda a,b: e5.dot(h[:,1+a], p[:,1+b]) * e5.dot(h[:,1+b], p[:,1+a]) % P
    return (T(0,1)*T(2,3) + T(0,2)*T(1,3) + T(0,3)*T(1,2)) % P
def pre(pts):
    h = pts['h']; p = pts['p']
    return det5rows(p[:,0], h[:,1], h[:,2], h[:,3], h[:,4])
cands = {
  'c4':        lambda q: pre(q) * E4(q) % P,
  'c2^2':      lambda q: pre(q) * C2sq(q) % P,
  'p1^2':      lambda q: pre(q) * (8*C2sq(q) % P) % P,
  'p2':        lambda q: pre(q) * ((2*C2sq(q) + 2*E4(q)) % P) % P,
  'p1^2-3p2':  lambda q: pre(q) * ((2*C2sq(q) - 6*E4(q)) % P) % P,
  'p1^2-4p2':  lambda q: pre(q) * ((-8*E4(q)) % P) % P,
}
pts = e5.random_points(rng, e5.canon_types(1,4), 60)
vals_basis = b1.evaluator()(pts)       # (6, N)
v_class = (K[0][:b1.dim, None] * vals_basis % P).sum(axis=0) % P
out = {}
for name, f in cands.items():
    v = f(pts)
    in_span = C.nmod_rank(np.vstack([vals_basis, v[None]])) == b1.dim
    # proportional to the class's one-form block?
    prop = C.nmod_rank(np.vstack([v_class[None], v[None]])) == 1
    out[name] = {'in_one_form_space': bool(in_span), 'proportional_to_class': bool(prop)}
res['candidates'] = out
# which candidates are delta_V cocycles (one-form block)
cv = {}
for name in ['c4', 'c2^2']:
    f = cands[name]
    cc = e5.Cochain({(1,4): f})
    q6 = e5.random_points(rng, e5.canon_types(1,5), 10)
    cv[name] = bool(np.all(e5.d_eval(cc, q6, 'V') == 0))
res['deltaV_cocycle'] = cv
# ratio of the class leading block to c4 on 60 points (normalise)
v4 = cands['c4'](pts)
ratios = set(int(v_class[i] * e5.inv(v4[i]) % P) for i in range(len(v4)) if v4[i] != 0)
res['distinct_ratios_class_over_c4'] = len(ratios)
res['seconds'] = round(time.time()-t0, 1)
print(json.dumps(res, indent=1))
np.save('/home/claude/audit/out/first_order_kernel_p%d.npy' % P, K)
