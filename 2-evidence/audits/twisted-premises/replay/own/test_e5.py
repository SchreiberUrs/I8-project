"""Self-tests of e5.py: graded Jacobi (on gauge-invariant data), delta^2 = 0, sign control."""
import sys, itertools
import numpy as np
sys.path.insert(0, '/home/claude/audit')
import e5
from e5 import P

rng = np.random.default_rng(20261130)

def as_elem(t, h, x):
    if t == 'V':
        return ('V', h % P, x % P)
    F = (h[..., :, None] * x[..., None, :] - h[..., None, :] * x[..., :, None]) % P
    return ('F', h % P, F)

def eq(e1, e2):
    return e1[0] == e2[0] and np.array_equal(e1[1], e2[1]) and np.array_equal(e1[2], e2[2])

def add(e1, e2, s=1):
    assert e1[0] == e2[0] and np.array_equal(e1[1], e2[1])
    return (e1[0], e1[1], (e1[2] + s * e2[2]) % P)

def br(t1, h1, x1, t2, h2, x2):
    return e5.bracket(t1, h1, x1, t2, h2, x2)

ok = True
for types in itertools.product('VF', repeat=3):
    pts = e5.random_points(rng, list(types) + ['V'], 50)  # extra leg only to make sum h free
    (tx, ty, tz) = types
    hx, hy, hz = pts['h'][:, 0], pts['h'][:, 1], pts['h'][:, 2]
    px, py, pz = pts['p'][:, 0], pts['p'][:, 1], pts['p'][:, 2]
    # [x,[y,z]]
    t, h, p = br(ty, hy, py, tz, hz, pz); L = as_elem(*br(tx, hx, px, t, h, p))
    t, h, p = br(tx, hx, px, ty, hy, py); R1 = as_elem(*br(t, h, p, tz, hz, pz))
    t, h, p = br(tx, hx, px, tz, hz, pz); R2 = as_elem(*br(ty, hy, py, t, h, p))
    sgn = -1 if (e5.parity_g(tx) and e5.parity_g(ty)) else 1
    R = add(R1, R2, sgn)
    good = eq(L, R)
    # graded antisymmetry
    A = as_elem(*br(tx, hx, px, ty, hy, py)); B = as_elem(*br(ty, hy, py, tx, hx, px))
    s2 = 1 if (e5.parity_g(tx) and e5.parity_g(ty)) else -1   # [y,x] = -(-1)^{|x||y|}[x,y]
    good2 = eq(B, (A[0], A[1], (s2 * A[2]) % P))
    print('Jacobi', types, good, ' antisym', good2)
    ok = ok and good and good2

# divergence-free / closedness of outputs: h.x = 0 for vector outputs
for types in [('V','V'), ('F','F')]:
    pts = e5.random_points(rng, list(types) + ['V'], 20)
    t, h, x = br(types[0], pts['h'][:,0], pts['p'][:,0], types[1], pts['h'][:,1], pts['p'][:,1])
    print('div-free output', types, np.all(e5.dot(h, x) == 0))
    ok = ok and np.all(e5.dot(h, x) == 0)

# random gauge-invariant graded-symmetric cochains
def random_cochain(nF, nV, seed):
    r = np.random.default_rng(seed)
    U = r.integers(0, P, size=(nF, 2, 5)); L = r.integers(0, P, size=(nV, 5))
    H = r.integers(0, P, size=(3, 5))
    def raw(q, perm):
        h = q['h']; p = q['p']
        v = np.ones(h.shape[0], dtype=np.int64)
        for slot, leg in enumerate(perm):
            if leg < nF:
                hh, aa = h[:, leg], p[:, leg]
                u, w = U[slot]
                Fv = (e5.dot(hh, u) * e5.dot(aa, w) - e5.dot(hh, w) * e5.dot(aa, u)) % P
                v = v * Fv % P
            else:
                v = v * e5.dot(p[:, leg], L[slot - nF]) % P
        # polynomial in momenta: product of slot-dependent linear forms of permuted legs
        v = v * e5.dot(h[:, perm[0]], H[0]) % P
        v = v * e5.dot(h[:, perm[-1]], H[1]) % P
        return v
    def f(q):
        out = np.zeros(q['h'].shape[0], dtype=np.int64)
        for pf in itertools.permutations(range(nF)):
            for pv in itertools.permutations(range(nF, nF + nV)):
                s = e5._perm_sign([i - nF for i in pv])
                v = raw(q, list(pf) + list(pv))
                out = (out + (v if s > 0 else P - v)) % P
        return out
    return f

for (nF, nV) in [(0, 3), (1, 2), (2, 1), (3, 0), (2, 2), (1, 3)]:
    n = nF + nV
    blocks = {}
    for a in range(0, n + 1):
        blocks[(a, n - a)] = random_cochain(a, n - a, 1000 + 10 * a + n)
    c = e5.Cochain(blocks)
    dc = e5.DCochain(c)
    for types in itertools.product('VF', repeat=n + 2):
        if types.count('F') < 0: continue
    zeros = 0; tot = 0; nz = 0
    for a2 in range(0, n + 3):
        types = ['F'] * a2 + ['V'] * (n + 2 - a2)
        rng.shuffle(types)
        pts = e5.random_points(rng, types, 3)
        v = e5.d_eval(dc, pts)
        v1 = e5.d_eval(c, e5.random_points(rng, types[:-1], 3))
        tot += 1; zeros += int(np.all(v == 0)); nz += int(np.any(v1 != 0))
    print('delta^2=0 for n =', n, ':', zeros, 'of', tot, '(delta c nonzero on', nz, ')')
    ok = ok and zeros == tot
print('ALL OK' if ok else 'FAIL')
