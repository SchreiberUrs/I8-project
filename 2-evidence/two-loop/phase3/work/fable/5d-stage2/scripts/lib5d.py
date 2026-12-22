"""
lib5d.py -- common exact machinery for the five-dimensional stage-2 computations.

Conventions (all written to inputs/conventions.json by 10_conventions.py):

* Complexified spacetime C^5 = L + L* + C e with L a maximal isotropic 2-plane.  Basis order
      b_0 = l_1, b_1 = l_2 (basis of L),  b_2 = l_1*, b_3 = l_2* (dual basis of L*),  b_4 = e.
  Metric G(l_i, l_j*) = delta_ij, G(e,e) = 1, all other entries zero.  Everything is rational in this basis.
* Spinors S = Lambda^* L*, basis (1, e1, e2, e1^e2).  gamma(l_i) = 2 iota_i, gamma(l_i*) = e_i ^ ,
  gamma(e) = (-1)^degree.  {gamma_mu, gamma_nu} = 2 G_mu nu.
* Symplectic form Omega on S with Omega gamma_mu Omega^{-1} = gamma_mu^T (Omega gamma_mu antisymmetric).
  Bracket <x y> = x^T Omega y.
* A null momentum p has ker(pslash) of dimension 2.  lambda = (lambda^1, lambda^2) (4x2) spans it and is normalized
  by  pslash = (lambda^1 lambda^2^T - lambda^2 lambda^1^T) Omega.
* One-particle states of the minimal supergravity multiplet: superfield Phi(z, eta), cubic in the commuting
  little-group spinor z_a, polynomial in the Grassmann doublet eta_a.
  Supercharges  Q^1_A = sum_i lambda_iA^a eta_ia ,  Q^2_A = sum_i lambda_iA^a d/d eta_ia .

Arithmetic: exact rationals (fractions.Fraction) in small matrices; a prime field for large ranks.
"""
from fractions import Fraction as Fr
import itertools
import random

P_DEFAULT = 2147483629          # prime below 2^31, congruent to 1 mod 4 is not needed (no sqrt(-1) anywhere)

# ---------------------------------------------------------------------------------------------- small linear algebra

def mat(rows):
    return [[Fr(x) for x in r] for r in rows]


def zeros(n, m):
    return [[Fr(0)] * m for _ in range(n)]


def eye(n):
    M = zeros(n, n)
    for i in range(n):
        M[i][i] = Fr(1)
    return M


def mm(A, B):
    n, k, m = len(A), len(B), len(B[0])
    return [[sum(A[i][l] * B[l][j] for l in range(k) if A[i][l] != 0) for j in range(m)] for i in range(n)]


def mv(A, v):
    return [sum(a * x for a, x in zip(row, v) if a != 0) for row in A]


def tr(A):
    return [list(r) for r in zip(*A)]


def madd(A, B, c=1):
    return [[a + c * b for a, b in zip(ra, rb)] for ra, rb in zip(A, B)]


def smul(c, A):
    return [[c * a for a in r] for r in A]


def rref(M, ncols=None):
    """reduced row echelon form over Q; returns (R, pivots)"""
    M = [list(r) for r in M]
    nrows = len(M)
    ncols = ncols if ncols is not None else (len(M[0]) if M else 0)
    piv = []
    r = 0
    for c in range(ncols):
        pr = None
        for i in range(r, nrows):
            if M[i][c] != 0:
                pr = i; break
        if pr is None:
            continue
        M[r], M[pr] = M[pr], M[r]
        inv = 1 / M[r][c]
        M[r] = [x * inv for x in M[r]]
        for i in range(nrows):
            if i != r and M[i][c] != 0:
                f = M[i][c]
                M[i] = [x - f * y for x, y in zip(M[i], M[r])]
        piv.append(c)
        r += 1
        if r == nrows:
            break
    return M[:r], piv


def nullspace(M, ncols=None):
    ncols = ncols if ncols is not None else len(M[0])
    R, piv = rref(M, ncols)
    free = [c for c in range(ncols) if c not in piv]
    basis = []
    for f in free:
        v = [Fr(0)] * ncols
        v[f] = Fr(1)
        for row, pc in zip(R, piv):
            v[pc] = -row[f]
        basis.append(v)
    return basis


def rank(M):
    return len(rref(M)[1]) if M else 0


def solve(A, b):
    """one solution x of A x = b over Q (A list of rows), or None"""
    n = len(A[0])
    aug = [list(r) + [bb] for r, bb in zip(A, b)]
    R, piv = rref(aug, n + 1)
    if n in piv:
        return None
    x = [Fr(0)] * n
    for row, pc in zip(R, piv):
        x[pc] = row[n]
    return x


def det(M):
    M = [list(r) for r in M]
    n = len(M); d = Fr(1)
    for c in range(n):
        pr = next((i for i in range(c, n) if M[i][c] != 0), None)
        if pr is None:
            return Fr(0)
        if pr != c:
            M[c], M[pr] = M[pr], M[c]; d = -d
        d *= M[c][c]
        inv = 1 / M[c][c]
        for i in range(c + 1, n):
            if M[i][c] != 0:
                f = M[i][c] * inv
                M[i] = [x - f * y for x, y in zip(M[i], M[c])]
    return d

# ---------------------------------------------------------------------------------------------- Clifford algebra

D = 5
G = zeros(5, 5)
G[0][2] = G[2][0] = G[1][3] = G[3][1] = G[4][4] = Fr(1)
GINV = [list(r) for r in G]                      # G is its own inverse in this basis

# spinor basis: index = bitmask over (e1, e2): 0 -> 1, 1 -> e1, 2 -> e2, 3 -> e1^e2
def _wedge(i):
    M = zeros(4, 4)
    for m in range(4):
        if not (m >> i) & 1:
            sign = -1 if (i == 1 and (m & 1)) else 1          # e2 ^ e1 = - e1^e2
            M[m | (1 << i)][m] = Fr(sign)
    return M


def _iota(i):
    M = zeros(4, 4)
    for m in range(4):
        if (m >> i) & 1:
            sign = -1 if (i == 1 and (m & 1)) else 1          # iota_2 (e1^e2) = - e1
            M[m & ~(1 << i)][m] = Fr(sign)
    return M


GAMMA = [smul(2, _iota(0)), smul(2, _iota(1)), _wedge(0), _wedge(1),
         [[Fr((-1) ** bin(m).count("1")) if m == k else Fr(0) for k in range(4)] for m in range(4)]]


def _find_omega():
    # unknown antisymmetric 4x4 Omega with Omega gamma_mu = gamma_mu^T Omega
    idx = [(a, b) for a in range(4) for b in range(a + 1, 4)]
    rows = []
    for mu in range(5):
        g = GAMMA[mu]
        for a in range(4):
            for b in range(4):
                row = [Fr(0)] * len(idx)
                for k, (c, d_) in enumerate(idx):
                    # Omega = sum x_k (E_cd - E_dc);  (Omega g - g^T Omega)[a][b]
                    row[k] += (g[d_][b] if a == c else 0) - (g[c][b] if a == d_ else 0)
                    row[k] -= (g[c][a] if b == d_ else 0) - (g[d_][a] if b == c else 0)
                rows.append(row)
    ns = nullspace(rows, len(idx))
    assert len(ns) == 1
    v = ns[0]
    # normalize <1, e1^e2> = +1
    Om = zeros(4, 4)
    for k, (c, d_) in enumerate(idx):
        Om[c][d_] = v[k]; Om[d_][c] = -v[k]
    s = Om[0][3]
    return smul(1 / s, Om)


OMEGA = _find_omega()


def slash(p):
    M = zeros(4, 4)
    for mu in range(5):
        if p[mu] != 0:
            M = madd(M, GAMMA[mu], p[mu])
    return M


def dot(p, q):
    return p[0] * q[2] + p[2] * q[0] + p[1] * q[3] + p[3] * q[1] + p[4] * q[4]


def lower(p):
    return [p[2], p[3], p[0], p[1], p[4]]


def br(x, y):
    return sum(x[a] * OMEGA[a][b] * y[b] for a in range(4) for b in range(4) if OMEGA[a][b] != 0)


def comm(A, B):
    return madd(mm(A, B), mm(B, A), -1)


# Lorentz generators: vector representation (M_{mu nu})^rho_sigma and spinor representation
def lorentz_generators():
    """list of (V, S, (mu, nu)):  V acts on contravariant vector components, S = [gamma_mu, gamma_nu]/4 on spinors,
       with [S, slash(v)] = slash(V v)."""
    gens = []
    for mu in range(5):
        for nu in range(mu + 1, 5):
            V = [[(G[nu][sig] if rho == mu else 0) - (G[mu][sig] if rho == nu else 0) for sig in range(5)] for rho in range(5)]
            V = [[Fr(x) for x in r] for r in V]
            S = smul(Fr(1, 4), comm(GAMMA[mu], GAMMA[nu]))
            gens.append((V, S, (mu, nu)))
    return gens


LORENTZ = lorentz_generators()

# ---------------------------------------------------------------------------------------------- kinematics

def rand_fr(rng, lo=-9, hi=9, den=3):
    while True:
        x = Fr(rng.randint(lo, hi), rng.randint(1, den))
        if x != 0:
            return x


def rand_null(rng):
    while True:
        p0, p1, p3, p4 = (rand_fr(rng) for _ in range(4))
        p2 = -(2 * p1 * p3 + p4 * p4) / (2 * p0)
        p = [p0, p1, p2, p3, p4]
        if all(x != 0 for x in p):
            return p


def momenta(n, rng):
    """n null momenta summing to zero, generic"""
    while True:
        ps = [rand_null(rng) for _ in range(n - 2)]
        P = [sum(p[m] for p in ps) for m in range(5)]
        q = rand_null(rng)
        Pq = dot(P, q)
        if Pq == 0:
            continue
        t = -dot(P, P) / (2 * Pq)
        if t == 0:
            continue
        pn1 = [t * x for x in q]
        pn = [-(a + b) for a, b in zip(P, pn1)]
        ps = ps + [pn1, pn]
        if all(dot(p, p) == 0 for p in ps) and all(any(x != 0 for x in p) for p in ps):
            return ps


def spinors(p):
    """4x2 list lam[A][a] with pslash = (lam^1 lam^2^T - lam^2 lam^1^T) Omega"""
    ps = slash(p)
    ns = nullspace(ps, 4)
    assert len(ns) == 2, "momentum is not null or is zero"
    l1, l2 = ns
    N = [[sum((l1[a] * l2[c] - l2[a] * l1[c]) * OMEGA[c][b] for c in range(4)) for b in range(4)] for a in range(4)]
    c = None
    for a in range(4):
        for b in range(4):
            if N[a][b] != 0:
                c = ps[a][b] / N[a][b]; break
        if c is not None:
            break
    l1 = [c * x for x in l1]
    lam = [[l1[A], l2[A]] for A in range(4)]
    return lam


def check_spinors(p, lam):
    ps = slash(p)
    l1 = [lam[A][0] for A in range(4)]; l2 = [lam[A][1] for A in range(4)]
    N = [[sum((l1[a] * l2[c] - l2[a] * l1[c]) * OMEGA[c][b] for c in range(4)) for b in range(4)] for a in range(4)]
    return N == ps and br(l1, l2) == 0


def vec_from_bispinor(x, y):
    """the vector v_mu = x^T Omega gamma_mu y (lower index)"""
    return [sum(x[a] * OMEGA[a][b] * GAMMA[mu][b][c] * y[c] for a in range(4) for b in range(4) for c in range(4)
                if OMEGA[a][b] != 0 and GAMMA[mu][b][c] != 0) for mu in range(5)]


def fieldstrength(u):
    """F_{mu nu} = u^T Omega gamma_{mu nu} u for a commuting spinor u (lower indices), gamma_{mu nu} = [g_mu, g_nu]/2"""
    F = zeros(5, 5)
    for mu in range(5):
        for nu in range(mu + 1, 5):
            g = smul(Fr(1, 2), comm(GAMMA[mu], GAMMA[nu]))
            val = sum(u[a] * OMEGA[a][b] * g[b][c] * u[c] for a in range(4) for b in range(4) for c in range(4)
                      if OMEGA[a][b] != 0 and g[b][c] != 0)
            F[mu][nu] = val; F[nu][mu] = -val
    return F


def polarization(p, u, r):
    """polarization vector eps^mu (upper index) with p_[mu eps_nu] = F_{mu nu}(u)/2... normalized by
       F_{mu nu} = p_mu eps_nu - p_nu eps_mu ;  reference vector r (upper index), eps.r = 0"""
    F = fieldstrength(u)
    pr = dot(p, r)
    eps_low = [sum(r[mu] * F[mu][nu] for mu in range(5)) / pr for nu in range(5)]
    return lower(eps_low)            # raise the index (G is an involution in this basis)

# ---------------------------------------------------------------------------------------------- epsilon tensor

def perm_sign(p):
    p = list(p); s = 1
    for i in range(len(p)):
        for j in range(i + 1, len(p)):
            if p[i] > p[j]:
                s = -s
    return s


def eps5(*vecs):
    """epsilon_{mu nu rho sigma lambda} v1^mu ... v5^lambda with epsilon_{01234} = +1 in the basis (l1,l2,l1*,l2*,e)"""
    return det([list(v) for v in vecs])

# ---------------------------------------------------------------------------------------------- Grassmann polynomials

class GP:
    """polynomials in commuting variables times monomials in ordered Grassmann variables; coefficients arbitrary field"""
    __slots__ = ("d",)

    def __init__(self, d=None):
        self.d = {k: v for k, v in (d or {}).items() if v != 0}

    @staticmethod
    def const(c):
        return GP({((), ()): c})

    @staticmethod
    def even(name, power=1):
        return GP({(((name, power),), ()): Fr(1)})

    @staticmethod
    def odd(name):
        return GP({((), (name,)): Fr(1)})

    def __add__(self, o):
        if not isinstance(o, GP):
            o = GP.const(o)
        r = dict(self.d)
        for k, v in o.d.items():
            r[k] = r.get(k, 0) + v
        return GP(r)
    __radd__ = __add__

    def __neg__(self):
        return GP({k: -v for k, v in self.d.items()})

    def __sub__(self, o):
        return self + (-(o if isinstance(o, GP) else GP.const(o)))

    def __mul__(self, o):
        if not isinstance(o, GP):
            return GP({k: v * o for k, v in self.d.items()})
        r = {}
        for (e1, o1), v1 in self.d.items():
            for (e2, o2), v2 in o.d.items():
                if set(o1) & set(o2):
                    continue
                ed = dict(e1)
                for n, pw in e2:
                    ed[n] = ed.get(n, 0) + pw
                merged = list(o1) + list(o2)
                sign = perm_sign([_ORD(x) for x in merged]) if len(merged) > 1 else 1
                key = (tuple(sorted(ed.items())), tuple(sorted(merged, key=_ORD)))
                r[key] = r.get(key, 0) + sign * v1 * v2
        return GP(r)
    __rmul__ = __mul__

    def iszero(self):
        return not self.d

    def dodd(self, name):
        """left derivative with respect to the Grassmann variable"""
        r = {}
        for (e, o), v in self.d.items():
            if name in o:
                pos = o.index(name)
                key = (e, o[:pos] + o[pos + 1:])
                r[key] = r.get(key, 0) + (-1) ** pos * v
        return GP(r)

    def deven(self, name):
        r = {}
        for (e, o), v in self.d.items():
            ed = dict(e)
            if name in ed:
                pw = ed[name]
                if pw == 1:
                    del ed[name]
                else:
                    ed[name] = pw - 1
                key = (tuple(sorted(ed.items())), o)
                r[key] = r.get(key, 0) + pw * v
        return GP(r)


def _ORD(x):
    return x          # Grassmann variables are compared by their names (tuples or strings)

# ---------------------------------------------------------------------------------------------- modular linear algebra
import numpy as np


def to_mod(x, p=P_DEFAULT):
    if isinstance(x, Fr):
        return (x.numerator % p) * pow(x.denominator % p, p - 2, p) % p
    return int(x) % p


def rank_mod(M, p=P_DEFAULT, return_pivots=False):
    """rank of an integer matrix (numpy int64, entries reduced mod p) over F_p"""
    M = np.array(M, dtype=np.int64) % p
    if M.size == 0:
        return (0, []) if return_pivots else 0
    nr, nc = M.shape
    r = 0
    piv = []
    for c in range(nc):
        if r == nr:
            break
        col = M[r:, c]
        nz = np.nonzero(col)[0]
        if nz.size == 0:
            continue
        pr = r + int(nz[0])
        if pr != r:
            M[[r, pr]] = M[[pr, r]]
        inv = pow(int(M[r, c]), p - 2, p)
        M[r] = (M[r] * inv) % p
        rows = np.nonzero(M[:, c])[0]
        rows = rows[rows != r]
        if rows.size:
            f = M[rows, c].copy()
            # split the multiplication to stay inside int64: entries < p < 2^31
            M[rows] = (M[rows] - (f[:, None] * M[r][None, :]) % p) % p
        piv.append(c)
        r += 1
    return (r, piv) if return_pivots else r


def nullspace_mod(M, p=P_DEFAULT):
    """basis of the right kernel over F_p (rows of the returned array)"""
    M = np.array(M, dtype=np.int64) % p
    nr, nc = M.shape
    r = 0
    piv = []
    for c in range(nc):
        if r == nr:
            break
        nz = np.nonzero(M[r:, c])[0]
        if nz.size == 0:
            continue
        pr = r + int(nz[0])
        if pr != r:
            M[[r, pr]] = M[[pr, r]]
        inv = pow(int(M[r, c]), p - 2, p)
        M[r] = (M[r] * inv) % p
        rows = np.nonzero(M[:, c])[0]
        rows = rows[rows != r]
        if rows.size:
            f = M[rows, c].copy()
            M[rows] = (M[rows] - (f[:, None] * M[r][None, :]) % p) % p
        piv.append(c)
        r += 1
    free = [c for c in range(nc) if c not in set(piv)]
    N = np.zeros((len(free), nc), dtype=np.int64)
    for k, f in enumerate(free):
        N[k, f] = 1
        for i, pc in enumerate(piv):
            N[k, pc] = (-M[i, f]) % p
    return N


def rat_reconstruct(a, p=P_DEFAULT, bound=None):
    """rational number n/d with n = a d mod p, |n|,|d| <= sqrt(p/2); None if it does not exist"""
    import math
    a %= p
    if bound is None:
        bound = int(math.isqrt(p // 2))
    r0, r1 = p, a
    s0, s1 = 0, 1
    while r1 > bound:
        q = r0 // r1
        r0, r1 = r1, r0 - q * r1
        s0, s1 = s1, s0 - q * s1
    if s1 == 0 or abs(s1) > bound:
        return None
    return Fr(r1, s1)
