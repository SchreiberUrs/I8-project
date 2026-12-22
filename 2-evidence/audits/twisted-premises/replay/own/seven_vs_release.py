"""Own c7 (lambda * own Ward solution) against the release's stored seven-leg tensor (daughter frames).
Data from the public D9-ordinary-ten-wave.zip (read with python -I; data files only)."""
import sys, gzip, json, pickle, numpy as np
sys.path.insert(0,'/home/claude/audit')
import e5, cochains as C
P = 2147483647; e5.set_prime(P); inv = e5.inv
D = '/home/claude/d9data/'
z = json.load(gzip.open(D + 'd9-seven-evaluation-map.json.gz', 'rt')); frames = z['frames']
class Loaded:
    def __init__(self, d): self.nF, self.nV, self.m, self.basis, self.dim = d['nF'], d['nV'], d['m'], d['basis'], d['dim']
    evaluator = C.Block.evaluator
blocks = [Loaded(pickle.load(open('/home/claude/audit/out/pos7_F%d_p%d.pkl' % (a, P), 'rb'))) for a in (1,3,5,7)]
mc7 = C.MultiCochain(blocks)
W = np.load('/home/claude/audit/out/ward7_solution_p%d.npy' % P)
x = np.load('/home/claude/audit/out/c7lead_solution_p%d.npy' % P)
i0 = int(np.nonzero(W[:67])[0][0]); lam = x[i0] * inv(W[i0]) % P
c7 = W * lam % P
rng = np.random.default_rng(31337)
res = {}
for b, nsamp in ((5, 600), (7, 300)):
    lines = open(D + 'd9-physical-coefficients-%d.txt' % b).read().split('\n')
    den = int(lines[0])
    X = {}
    for line in open(D + 'd9-daughter-values-%d.txt' % b):
        i, y = line.split()[:2]; X[int(i)] = int(y)
    idx = sorted(int(i) for i in rng.choice(sorted(X), size=nsamp, replace=False))
    assert all(len(frames[i][1]) == b and len(frames[i][0]) == 7 - b for i in idx)
    hF = np.array([[leg[0] for leg in frames[i][1]] for i in idx], dtype=np.int64) % P
    aF = np.array([[leg[1] for leg in frames[i][1]] for i in idx], dtype=np.int64) % P
    if b < 7:
        hV = np.array([[leg[0] for leg in frames[i][0]] for i in idx], dtype=np.int64) % P
        xV = np.array([[leg[1] for leg in frames[i][0]] for i in idx], dtype=np.int64) % P
        assert not (e5.dot(hV, xV)).any()
    else:
        hV = np.zeros((len(idx), 0, 5), dtype=np.int64); xV = hV.copy()
    h = np.concatenate([hF, hV], axis=1); p = np.concatenate([aF, xV], axis=1)
    assert not (h.sum(axis=1) % P).any()
    vals = mc7.eval({'types': e5.canon_types(b, 7 - b), 'h': h, 'p': p})
    mine = (c7[:, None] * vals % P).sum(axis=0) % P
    theirs = np.array([X[i] % P for i in idx], dtype=np.int64) * inv(den % P) % P
    both0 = int(np.sum((mine == 0) & (theirs == 0))); m0 = int(np.sum((mine == 0) & (theirs != 0))); t0 = int(np.sum((mine != 0) & (theirs == 0)))
    ratios = {}
    for m_, t_ in zip(mine, theirs):
        if m_ and t_: r = int(m_) * inv(int(t_)) % P; ratios[r] = ratios.get(r, 0) + 1
    def small(r):
        for d in range(1, 100):
            n = r * d % P
            if n < 10**6: return '%d/%d' % (n, d)
            if P - n < 10**6: return '-%d/%d' % (P - n, d)
        return str(r)
    res['block_%d_forms' % b] = {'frames': len(idx), 'both_zero': both0, 'only_mine_zero': m0, 'only_stored_zero': t0,
                                 'distinct_ratios': len(ratios), 'ratio': [small(r) for r in ratios]}
    print(b, res['block_%d_forms' % b], flush=True)
json.dump(res, open('/home/claude/audit/out/seven_vs_release.json', 'w'), indent=1)
