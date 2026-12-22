"""Second order, one-form block, on the positive seven-leg space (auditor's own code).
Equation: delta_V c7 = -O2, O2(F;V1..V7) = sum_{|I|=4} sgn(I,J) c(F; l(V_I), V_J), l from the first-order block."""
import sys, time, json, pickle, itertools, numpy as np
sys.path.insert(0,'/home/claude/audit')
import e5, cochains as C
prime = int(sys.argv[1]) if len(sys.argv) > 1 else 2147483647
e5.set_prime(prime); P = e5.P
rng = np.random.default_rng(4040 + prime % 97)
t0 = time.time()
b1 = C.SampledBlock(1, 6, 15, positive=True, rng=rng, n0=100, batch=200, seed=1001)
pickle.dump({'nF':1,'nV':6,'m':15,'basis':b1.basis,'dim':b1.dim,'sampled':b1.n_sampled,'last_inc':b1.last_inc,'prime':P},
            open('/home/claude/audit/out/pos7_F1_p%d.pkl' % P, 'wb'))
mc = C.MultiCochain([b1])

def det_rows(rows):   # rows: list of (N,5)
    return e5.det5(np.stack(rows, axis=-2))
def E4(hs, xs):       # hs, xs lists of 4 arrays (N,5): det(k_a . x_b)
    N = hs[0].shape[0]
    M = [[e5.dot(hs[a], xs[b]) for b in range(4)] for a in range(4)]
    out = np.zeros(N, dtype=np.int64)
    for perm in itertools.permutations(range(4)):
        s = e5._perm_sign(perm); t = np.ones(N, dtype=np.int64)
        for r_ in range(4): t = t * M[r_][perm[r_]] % P
        out = (out + (t if s > 0 else P - t)) % P
    return out
def C2(hs, xs):
    T = lambda a, b: e5.dot(hs[a], xs[b]) * e5.dot(hs[b], xs[a]) % P
    return (T(0,1)*T(2,3) + T(0,2)*T(1,3) + T(0,3)*T(1,2)) % P
SC = {'c4': E4, 'c2^2': C2}
def first_order_value(kind, a, hs, xs):
    return det_rows([a] + hs) * SC[kind](hs, xs) % P
def l_out(kind, hs, xs):
    """vector l with l.a = c(F_a; V1..V4)"""
    N = hs[0].shape[0]
    eye = np.eye(5, dtype=np.int64)
    s = SC[kind](hs, xs)
    out = np.zeros((N, 5), dtype=np.int64)
    for j in range(5):
        out[:, j] = det_rows([np.broadcast_to(eye[j], (N, 5))] + hs) * s % P
    return out
def O2(kind1, kind2, pts):
    """pts: 8 legs, leg 0 form, legs 1..7 vectors."""
    h = pts['h']; p = pts['p']; N = h.shape[0]
    tot = np.zeros(N, dtype=np.int64)
    for I in itertools.combinations(range(1, 8), 4):
        J = [j for j in range(1, 8) if j not in I]
        sgn = e5._perm_sign([q - 1 for q in list(I) + J])
        hs = [h[:, i] for i in I]; xs = [p[:, i] for i in I]
        l = l_out(kind1, hs, xs); hl = sum(hs) % P
        v = first_order_value(kind2, p[:, 0], [hl] + [h[:, j] for j in J], [l] + [p[:, j] for j in J])
        tot = (tot + (v if sgn > 0 else P - v)) % P
    return tot
res = {'prime': P, 'positive_dim_F1': b1.dim, 'sampled': b1.n_sampled, 'last_increase_at': b1.last_inc}
# check l_out consistency with the cochain on random 5-leg points
q = e5.random_points(rng, e5.canon_types(1,4), 5)
hs = [q['h'][:, i] for i in range(1,5)]; xs = [q['p'][:, i] for i in range(1,5)]
res['l_out_consistent'] = bool(np.all(e5.dot(l_out('c4', hs, xs), q['p'][:,0]) == first_order_value('c4', q['p'][:,0], hs, xs)))
NP = b1.dim + 40
pts = e5.random_points(rng, e5.canon_types(1, 7), NP)
A = C.d_eval_multi(mc, pts, 'V').T        # (NP, 67)
res['rank_deltaV_on_positive'] = C.nmod_rank(A)
print(res, round(time.time()-t0,1), flush=True)
srcs = {'c4,c4': O2('c4','c4',pts), 'c2^2,c2^2': O2('c2^2','c2^2',pts),
        'mixed': (O2('c4','c2^2',pts) + O2('c2^2','c4',pts)) % P}
for k, v in srcs.items():
    res['rank_with_O2[' + k + ']'] = C.nmod_rank(np.hstack([A, v[:, None]]))
    res['O2[' + k + '] nonzero'] = bool(np.any(v))
res['rank_with_both_controls'] = C.nmod_rank(np.hstack([A, srcs['c2^2,c2^2'][:, None], srcs['mixed'][:, None]]))
# solve A x = -O2[c4,c4]
Aug = np.hstack([A, ((-srcs['c4,c4']) % P)[:, None]])
K = C.nullspace(Aug)                     # should be 1-dim with last entry != 0
x = None
if K.shape[0] == 1 and K[0, -1] != 0:
    x = (K[0, :-1] * e5.inv((-K[0, -1]) % P)) % P
    res['solution_found'] = True
np.save('/home/claude/audit/out/c7lead_solution_p%d.npy' % P, x if x is not None else np.zeros(0))
# delta_V-cocycle check of the source O2 at nine legs is not done here (B did it); time
res['seconds'] = round(time.time() - t0, 1)
print(json.dumps(res, indent=1))
json.dump(res, open('/home/claude/audit/out/second_order_lead_p%d.json' % P, 'w'), indent=1)
