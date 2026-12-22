"""Plane Hamiltonian channel, auditor's own objects: c5 (own unique class, one-form block normalised to
det(a,k1..k4)det(k_a.x_b)), c7 = lambda * (own Ward solution), lambda fixed by delta_V c7 = -O2 (one-form block).
Also checks that delta_V's vector-form part equals the L-infinity (Lada-Markl) term sum chi <[l4(V_I),V_k],F>."""
import sys, json, pickle, itertools, numpy as np
sys.path.insert(0,'/home/claude/audit')
import e5, cochains as C
P = 2147483647; e5.set_prime(P)
inv = e5.inv
rng = np.random.default_rng(777)
b1 = C.Block(1,4,8,rng=rng, verbose=False); b3 = C.Block(3,2,9,rng=rng, verbose=False); b5 = C.Block(5,0,10,rng=rng, verbose=False)
mc5 = C.MultiCochain([b1,b3,b5])
D = C.d_matrix(mc5, 6, [1,3,5], rng, 30); K = C.nullspace(D); assert K.shape[0] == 1
kv = K[0]
def c5val(pts):
    v = mc5.eval(pts)
    return (kv[:, None] * v % P).sum(axis=0) % P
# normalise on the one-form block
q = e5.random_points(rng, e5.canon_types(1,4), 3)
def det_rows(rows): return e5.det5(np.stack(rows, axis=-2))
def E4(hs, xs):
    N = hs[0].shape[0]; M = [[e5.dot(hs[a], xs[b]) for b in range(4)] for a in range(4)]
    out = np.zeros(N, dtype=np.int64)
    for perm in itertools.permutations(range(4)):
        s = e5._perm_sign(perm); t = np.ones(N, dtype=np.int64)
        for r_ in range(4): t = t * M[r_][perm[r_]] % P
        out = (out + (t if s > 0 else P - t)) % P
    return out
hs = [q['h'][:, i] for i in range(1,5)]; xs = [q['p'][:, i] for i in range(1,5)]
target = det_rows([q['p'][:,0]] + hs) * E4(hs, xs) % P
act = c5val(q)
sc = {int(t) * inv(a) % P for t, a in zip(target, act)}; assert len(sc) == 1
kv = kv * sc.pop() % P
res = {}
# ---- check 1: VF part of delta_V on the c4 cochain equals the L-infinity term
def l4(hs, xs):
    N = hs[0].shape[0]; eye = np.eye(5, dtype=np.int64); s = E4(hs, xs)
    return np.stack([det_rows([np.broadcast_to(eye[j], (N,5))] + hs) * s % P for j in range(5)], axis=1)
c4co = e5.Cochain({(1,4): lambda qq: det_rows([qq['p'][:,0]] + [qq['h'][:,i] for i in range(1,5)]) * E4([qq['h'][:,i] for i in range(1,5)], [qq['p'][:,i] for i in range(1,5)]) % P})
p6 = e5.random_points(rng, e5.canon_types(1,5), 6)
VV = e5.d_eval(c4co, {'types': p6['types'], 'h': p6['h'], 'p': p6['p']}, 'V')   # full delta_V (VV + VF)
# VV part only: pairs of vectors
def part(pts, kind):
    types = pts['types']; n1 = len(types); deg = [e5.parity_s(t) for t in types]; out = np.zeros(pts['h'].shape[0], dtype=np.int64)
    for i in range(n1):
        for j in range(i+1, n1):
            if kind == 'VV' and not (types[i]=='V' and types[j]=='V'): continue
            if kind == 'VF' and not ((types[i]=='V') != (types[j]=='V')): continue
            e = deg[i]*sum(deg[:i]) + deg[j]*(sum(deg[:j]) - deg[i])
            t, h, x = e5.shifted_bracket(types[i], pts['h'][:,i], pts['p'][:,i], types[j], pts['h'][:,j], pts['p'][:,j])
            rest = [k for k in range(n1) if k not in (i,j)]
            v = c4co.eval({'types': (t,)+tuple(types[k] for k in rest), 'h': np.concatenate([h[:,None], pts['h'][:,rest]],1), 'p': np.concatenate([x[:,None], pts['p'][:,rest]],1)})
            out = (out + (v if e % 2 == 0 else P - v)) % P
    return out
vv = part(p6, 'VV'); vf = part(p6, 'VF')
# L-infinity term: sum_k chi(I|k) < [l4(V_I), V_k], F >,  I = vectors except k (in order), chi = (-1)^{#vectors after k}
h = p6['h']; p = p6['p']; Linf = np.zeros(6, dtype=np.int64)
for kk in range(1, 6):
    I = [i for i in range(1, 6) if i != kk]
    L = l4([h[:, i] for i in I], [p[:, i] for i in I]); hL = sum(h[:, i] for i in I) % P
    t, hb, xb = e5.bracket('V', hL, L, 'V', h[:, kk], p[:, kk])
    val = e5.dot(xb, p[:, 0])
    chi = (-1) ** (5 - kk)
    Linf = (Linf + (val if chi > 0 else P - val)) % P
res['deltaV_c4_total_zero'] = bool(np.all(VV == 0))
res['VV_nonzero'] = bool(np.any(vv))
res['VF_equals_Linfinity_term'] = bool(np.all(vf == Linf))
res['VF_equals_minus_Linfinity_term'] = bool(np.all(vf == (-Linf) % P))
print(res, flush=True)
# ---- c7 = lambda * Ward solution
class Loaded:
    def __init__(self, d): self.nF, self.nV, self.m, self.basis, self.dim = d['nF'], d['nV'], d['m'], d['basis'], d['dim']
    evaluator = C.Block.evaluator
blocks = [Loaded(pickle.load(open('/home/claude/audit/out/pos7_F%d_p%d.pkl' % (a, P), 'rb'))) for a in (1,3,5,7)]
mc7 = C.MultiCochain(blocks)
W = np.load('/home/claude/audit/out/ward7_solution_p%d.npy' % P)
x = np.load('/home/claude/audit/out/c7lead_solution_p%d.npy' % P)
i0 = int(np.nonzero(W[:67])[0][0]); lam = x[i0] * inv(W[i0]) % P
assert np.all((lam * W[:67] - x) % P == 0)
c7 = W * lam % P
def c7val(pts):
    v = mc7.eval(pts); return (c7[:, None] * v % P).sum(axis=0) % P
def taylor(vals, ts, n):
    m = len(ts); A = np.array([[pow(int(t), j, P) for j in range(m)] for t in ts], dtype=np.int64)
    Mx = np.hstack([A, np.array(vals, dtype=np.int64)[:, None] % P])
    import flint
    F = flint.nmod_mat(m, m+1, [int(v) for v in Mx.ravel()], P)
    R, rk = F.rref()
    return int(R[n, m])
out = []
for trial in range(2):
    k = np.zeros(5, dtype=np.int64); l = np.zeros(5, dtype=np.int64)
    k[:2] = rng.integers(1, P, 2); l[:2] = rng.integers(1, P, 2)
    xf = np.array([k[1], (-k[0]) % P, 0, 0, 0], dtype=np.int64); xg = np.array([l[1], (-l[0]) % P, 0, 0, 0], dtype=np.int64)
    Pz = int(e5.dot(xf, l)); Jkl = (xf + xg) % P
    qv = np.zeros((4,5), dtype=np.int64); av = np.zeros((4,5), dtype=np.int64)
    qv[:, 2:] = rng.integers(1, P, (4,3)); av[:, 2:] = rng.integers(1, P, (4,3))
    E = np.eye(5, dtype=np.int64)
    def out5(i, j, T=10):
        ts = list(range(1, T+1)); Y = []
        for m_ in range(5):
            grid = [(t1, t2) for t1 in ts for t2 in ts]; B = len(grid)
            hh = np.zeros((B,5,5), dtype=np.int64); pp = np.zeros((B,5,5), dtype=np.int64)
            for b, (t1, t2) in enumerate(grid):
                hh[b,1] = t1*qv[i] % P; hh[b,2] = t2*qv[j] % P; hh[b,3] = k; hh[b,4] = l
                hh[b,0] = (-(hh[b,1]+hh[b,2]+k+l)) % P
                pp[b,0] = E[m_]; pp[b,1] = av[i]; pp[b,2] = av[j]; pp[b,3] = xf; pp[b,4] = xg
            v = c5val({'types': e5.canon_types(3,2), 'h': hh, 'p': pp}).reshape(T, T)
            inner = [taylor(v[r], ts, 2) for r in range(T)]
            Y.append(taylor(inner, ts, 2))
        return Y
    def out7(T=18):
        ts = list(range(1, T+1)); Y = []; low = 0
        for m_ in range(5):
            hh = np.zeros((T,7,5), dtype=np.int64); pp = np.zeros((T,7,5), dtype=np.int64)
            for b, t in enumerate(ts):
                for i in range(4): hh[b,1+i] = t*qv[i] % P; pp[b,1+i] = av[i]
                hh[b,5] = k; hh[b,6] = l; hh[b,0] = (-(hh[b,1:5].sum(axis=0) + k + l)) % P
                pp[b,0] = E[m_]; pp[b,5] = xf; pp[b,6] = xg
            v = c7val({'types': e5.canon_types(5,2), 'h': hh, 'p': pp})
            low += sum(1 for n in range(8) if taylor(v, ts, n))
            Y.append(taylor(v, ts, 8))
        return Y, low
    def read(Y, power):
        pis = {int(Y[m_]) * inv(pow(Pz, power, P) * int(Jkl[m_]) % P) % P for m_ in range(2)}
        return (pis.pop() if len(pis) == 1 else None), all(v == 0 for v in Y[2:])
    pi1 = {}; shape = True
    for i in range(4):
        for j in range(i+1, 4):
            pv, tr = read(out5(i, j), 3); pi1[(i,j)] = pv; shape &= (pv is not None) and tr
    Y7, low = out7(); pi2, tr7 = read(Y7, 5)
    S = (pi1[(0,1)]*pi1[(2,3)] + pi1[(0,2)]*pi1[(1,3)] + pi1[(0,3)]*pi1[(1,2)]) % P
    r = pi2 * inv(S) % P if (pi2 is not None and S) else None
    out.append({'first_order_shape_ok': shape, 'pi1_all_nonzero': all(pi1.values()), 'second_order_low_coeffs_nonzero': low,
                'pi2_shape': pi2 is not None and tr7, 'ratio_mod_p': r, 'ratio_is_3/5': r == 3*inv(5) % P, 'ratio_is_-3/5': r == (-3*inv(5)) % P})
    print(out[-1], flush=True)
res['channel'] = out
json.dump(res, open('/home/claude/audit/out/moyal_own.json','w'), indent=1)
print(json.dumps(res, indent=1))
