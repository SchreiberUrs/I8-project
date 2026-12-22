"""
Independent implementation (twisted-premises auditor) of E(5,10) on Fourier modes and of its
scalar Chevalley-Eilenberg cochains, written from the definition, without reading agent B's code.

Conventions
-----------
* A leg is (type, h, pol): type 'V' (divergence-free vector field x e^{h.y}, h.x = 0, pol = x)
  or 'F' (closed two-form d(a e^{h.y}) = h ^ a e^{h.y}, pol = a, the potential, defined mod h).
* Brackets (from the definition of E(5,10): even part Vect_0, odd part Omega^2_cl, [F,F'] = Z with
  i_Z vol = F ^ F'):
    [V1,V2] = ((x1.h2) x2 - (x2.h1) x1) e^{(h1+h2).y}
    [V, F]  = L_V F = d i_V F,   potential a' = (x.hF) a - (x.a) hF
    [F, V]  = -[V, F]
    [F1,F2] = Z,  Z^i = det(e^i, h1, a1, h2, a2)          (u = 1)
* Cochains are graded-symmetric functions on g[1]: vectors odd, forms even.
  CE differential: (dc)(z_1..z_{n+1}) = sum_{i<j} eps_ij c(l(z_i,z_j), z_1..^i..^j..),
  l(sx,sy) = (-1)^{|x|} s[x,y] (|x| = parity in g: V 0, F 1); eps_ij the Koszul sign of moving
  z_i z_j to the front (degrees in g[1]).
* All arithmetic modulo a prime P (< 2^31), numpy int64.
"""
import itertools, math
import numpy as np

P = 2147483647  # 2^31 - 1 (prime); changeable via set_prime

def set_prime(p):
    global P
    P = p

def inv(a):
    return pow(int(a) % P, P - 2, P)

# ---------------------------------------------------------------- linear algebra helpers
_PERM5 = list(itertools.permutations(range(5)))
def _perm_sign(p):
    s = 1
    p = list(p)
    for i in range(len(p)):
        while p[i] != i:
            j = p[i]
            p[i], p[j] = p[j], p[i]
            s = -s
    return s
_PERM5_SIGN = [_perm_sign(p) for p in _PERM5]

def det5(rows):
    """rows: array (..., 5, 5) int64 mod P. Leibniz formula, vectorized over leading dims."""
    rows = np.asarray(rows, dtype=np.int64) % P
    out = np.zeros(rows.shape[:-2], dtype=np.int64)
    for p, s in zip(_PERM5, _PERM5_SIGN):
        t = rows[..., 0, p[0]]
        for r in range(1, 5):
            t = (t * rows[..., r, p[r]]) % P
        out = (out + (t if s > 0 else P - t)) % P
    return out

def dot(u, v):
    return (np.asarray(u, dtype=np.int64) * np.asarray(v, dtype=np.int64) % P).sum(axis=-1) % P

# ---------------------------------------------------------------- legs and brackets
# A batch of points: dict with 'types' (tuple of 'V'/'F', length n), 'h' (N,n,5), 'p' (N,n,5)

def bracket(t1, h1, p1, t2, h2, p2):
    """Bracket of two legs (vectorized over N). Returns (type, h, pol)."""
    h = (h1 + h2) % P
    if t1 == 'V' and t2 == 'V':
        c1 = dot(p1, h2)[..., None]
        c2 = dot(p2, h1)[..., None]
        x = (c1 * p2 - c2 * p1) % P
        return 'V', h, x
    if t1 == 'V' and t2 == 'F':
        x, a, hF = p1, p2, h2
        c1 = dot(x, hF)[..., None]
        c2 = dot(x, a)[..., None]
        return 'F', h, (c1 * a - c2 * hF) % P
    if t1 == 'F' and t2 == 'V':
        t, hh, aa = bracket('V', h2, p2, 'F', h1, p1)
        return 'F', hh, (-aa) % P
    # F, F
    N = h1.shape[:-1]
    eye = np.eye(5, dtype=np.int64)
    Z = np.zeros(h1.shape, dtype=np.int64)
    for i in range(5):
        M = np.stack([np.broadcast_to(eye[i], h1.shape), h1, p1, h2, p2], axis=-2)
        Z[..., i] = det5(M)
    return 'V', h, Z

# ---------------------------------------------------------------- random points
def random_points(rng, types, N, ensure_div_free=True):
    n = len(types)
    h = rng.integers(0, P, size=(N, n, 5), dtype=np.int64)
    h[:, n - 1, :] = (-h[:, :n - 1, :].sum(axis=1)) % P
    pol = rng.integers(0, P, size=(N, n, 5), dtype=np.int64)
    for k, t in enumerate(types):
        if t == 'V':
            # solve h.x = 0 for x[4]
            s = (h[:, k, :4] * pol[:, k, :4] % P).sum(axis=1) % P
            invh = np.array([inv(v) for v in h[:, k, 4]], dtype=np.int64)
            pol[:, k, 4] = (-s % P) * invh % P
    return {'types': tuple(types), 'h': h, 'p': pol}

def parity_g(t):   # parity in g
    return 0 if t == 'V' else 1
def parity_s(t):   # parity in g[1]
    return 1 if t == 'V' else 0

def shifted_bracket(t1, h1, p1, t2, h2, p2):
    t, h, x = bracket(t1, h1, p1, t2, h2, p2)
    if parity_g(t1) == 1:
        x = (-x) % P
    return t, h, x

# ---------------------------------------------------------------- reorder legs into a canonical type pattern
def koszul_sort(types, key):
    """Stable sort legs by key; return permutation and Koszul sign (vectors odd)."""
    order = sorted(range(len(types)), key=lambda i: (key(types[i]), i))
    # sign: count inversions among odd elements
    sign = 1
    lst = list(order)
    for i in range(len(lst)):
        for j in range(i + 1, len(lst)):
            if lst[i] > lst[j] and parity_s(types[lst[i]]) and parity_s(types[lst[j]]):
                sign = -sign
    return order, sign

CANON_KEY = lambda t: 0 if t == 'F' else 1   # canonical pattern: forms first, then vectors

def canon_types(nF, nV):
    return tuple(['F'] * nF + ['V'] * nV)

# ---------------------------------------------------------------- CE differential on callables
class Cochain:
    """A graded-symmetric cochain given blockwise: blocks[(nF,nV)] = callable(points)->(N,)
    where points has canonical types (forms first)."""
    def __init__(self, blocks):
        self.blocks = dict(blocks)

    def eval(self, pts):
        types = pts['types']
        nF = types.count('F'); nV = types.count('V')
        f = self.blocks.get((nF, nV))
        N = pts['h'].shape[0]
        if f is None:
            return np.zeros(N, dtype=np.int64)
        order, sign = koszul_sort(types, CANON_KEY)
        q = {'types': canon_types(nF, nV), 'h': pts['h'][:, order, :], 'p': pts['p'][:, order, :]}
        v = f(q) % P
        return v if sign > 0 else (-v) % P

def d_eval(c, pts, which='all'):
    """Evaluate (delta c) at pts (n+1 legs, any type pattern). which: 'all','V','F'."""
    types = pts['types']
    n1 = len(types)
    N = pts['h'].shape[0]
    out = np.zeros(N, dtype=np.int64)
    deg = [parity_s(t) for t in types]
    for i in range(n1):
        for j in range(i + 1, n1):
            ff = types[i] == 'F' and types[j] == 'F'
            if which == 'V' and ff:
                continue
            if which == 'F' and not ff:
                continue
            e = deg[i] * sum(deg[:i]) + deg[j] * (sum(deg[:j]) - deg[i])
            t, h, x = shifted_bracket(types[i], pts['h'][:, i], pts['p'][:, i],
                                      types[j], pts['h'][:, j], pts['p'][:, j])
            rest = [k for k in range(n1) if k != i and k != j]
            nt = (t,) + tuple(types[k] for k in rest)
            nh = np.concatenate([h[:, None, :], pts['h'][:, rest, :]], axis=1)
            npol = np.concatenate([x[:, None, :], pts['p'][:, rest, :]], axis=1)
            v = c.eval({'types': nt, 'h': nh, 'p': npol})
            out = (out + (v if e % 2 == 0 else (-v) % P)) % P
    return out

class DCochain(Cochain):
    """delta of a Cochain, as a Cochain (lazy)."""
    def __init__(self, c, which='all'):
        self.c = c; self.which = which
    def eval(self, pts):
        return d_eval(self.c, pts, self.which)
