"""Ward system of the ten constant two-forms on the positive seven-leg spaces (auditor's own code)."""
import sys, time, json, pickle, numpy as np
sys.path.insert(0,'/home/claude/audit')
import e5, cochains as C
prime = int(sys.argv[1]) if len(sys.argv) > 1 else 2147483647
e5.set_prime(prime); P = e5.P
rng = np.random.default_rng(777000 + prime % 1000)
t0 = time.time()
class Loaded:
    def __init__(self, d):
        self.nF, self.nV, self.m, self.basis, self.dim = d['nF'], d['nV'], d['m'], d['basis'], d['dim']
    evaluator = C.Block.evaluator
blocks = [Loaded(pickle.load(open('/home/claude/audit/out/pos7_F%d_p%d.pkl' % (a, P), 'rb'))) for a in (1,3,5,7)]
mc = C.MultiCochain(blocks)
dims = [b.dim for b in blocks]
print('dims', dims, 'K', mc.K, flush=True)

def ward_rows(k, N):
    """rows of W_b at N random configurations with k forms (canonical), random simple b = u ^ w."""
    pts = e5.random_points(rng, e5.canon_types(k, 7 - k), N)
    u = rng.integers(0, P, size=(N, 5), dtype=np.int64); w = rng.integers(0, P, size=(N, 5), dtype=np.int64)
    types = pts['types']
    tot = np.zeros((mc.K, N), dtype=np.int64)
    nvec_before = 0
    eye = np.eye(5, dtype=np.int64)
    for i, t in enumerate(types):
        h = pts['h'].copy(); p = pts['p'].copy()
        if t == 'V':
            x = p[:, i]
            newp = (-(e5.dot(u, x)[:, None] * w - e5.dot(w, x)[:, None] * u)) % P
            p[:, i] = newp; nt = list(types); nt[i] = 'F'
        else:
            a = p[:, i]; hh = h[:, i]
            Z = np.zeros((N, 5), dtype=np.int64)
            for j in range(5):
                Z[:, j] = e5.det5(np.stack([np.broadcast_to(eye[j], (N, 5)), u, w, hh, a], axis=-2))
            p[:, i] = Z; nt = list(types); nt[i] = 'V'
        v = mc.eval({'types': tuple(nt), 'h': h, 'p': p})
        tot = (tot + (v if nvec_before % 2 == 0 else (-v) % P)) % P
        if t == 'V':
            nvec_before += 1
    return tot.T

ROWS = {0: 120, 2: 720, 4: 700, 6: 260}
mats = []
for k in (0, 2, 4, 6):
    tk = time.time()
    mats.append(ward_rows(k, ROWS[k]))
    print('k =', k, 'rows', ROWS[k], 'time %.0f s' % (time.time() - tk), flush=True)
W = np.concatenate(mats, axis=0)
np.save('/home/claude/audit/out/ward7_W_p%d.npy' % P, W)
res = {'prime': P, 'dims': dims, 'unknowns': mc.K, 'equations': int(W.shape[0])}
res['rank'] = C.nmod_rank(W)
Kn = C.nullspace(W)
res['solutions'] = int(Kn.shape[0])
# rank using only blocks 1,3,5 (as B's first line)
K135 = dims[0] + dims[1] + dims[2]
rows135 = np.concatenate(mats[:3], axis=0)[:, :K135]
res['rank_blocks_135_k024'] = C.nmod_rank(rows135)
if Kn.shape[0] == 1:
    sol = Kn[0]
    np.save('/home/claude/audit/out/ward7_solution_p%d.npy' % P, sol)
    off = np.cumsum([0] + dims)
    res['solution_nonzero_by_block'] = [bool(np.any(sol[off[i]:off[i+1]])) for i in range(4)]
res['seconds'] = round(time.time() - t0, 1)
print(json.dumps(res, indent=1))
json.dump(res, open('/home/claude/audit/out/ward7_p%d.json' % P, 'w'), indent=1)
