"""
onshell4.py -- polynomial on-shell tensors of the five-dimensional minimal supergravity multiplet at n >= 4 points,
their evaluation on random kinematics over a prime field, and the rigid supersymmetry differential with constant
ghosts.  Used by 40_ward_cohomology.py.

Model.  A local n-point tensor built from linearized curvatures and their derivatives is a polynomial in
    lambda_i^{A a}  (spinor-helicity variables),  z_i (cubic),  eta_i (Grassmann),  epsilon_1, epsilon_2 (ghosts)
invariant under Sp(4) x prod_i SL(2)_i.  By the first fundamental theorems it is a polynomial in
    u_i = lambda_i z_i,  theta_i = lambda_i eta_i,  p_i = lambda_i lambda_i,  (z_i . eta_i),  (eta_i . eta_i),
with all spinor indices contracted by Omega.  After the on-shell relations and momentum conservation the
contractions reduce to the generators listed in `generators`.  Curvature-built tensors only: Chern-Simons-type
terms with an undifferentiated potential are not in this model.

Q = sum_i sum_a ( <eps_1 lambda_i^a> eta_ia + <eps_2 lambda_i^a> epsilon_{ab} d/d eta_ib ).
"""
import itertools
import random
import numpy as np
from lib5d import *

P = P_DEFAULT


def modint(x):
    return to_mod(x, P)

# ---------------------------------------------------------------------------------------------- Grassmann algebra


class Gr:
    """exterior algebra on ng generators, elements as dict {bitmask: int mod P}; generator index g <-> bit g"""
    def __init__(self, ng):
        self.ng = ng

    @staticmethod
    def mul(a, b):
        out = {}
        for ma, va in a.items():
            for mb, vb in b.items():
                if ma & mb:
                    continue
                # sign: number of pairs (i in ma, j in mb) with i > j
                s = 0
                t = mb
                while t:
                    low = t & -t
                    s += bin(ma & ~(low - 1) & ~low).count("1")      # bits of ma above low
                    t ^= low
                v = va * vb % P
                if s & 1:
                    v = P - v
                m = ma | mb
                out[m] = (out.get(m, 0) + v) % P
        return {k: v for k, v in out.items() if v}


def wedge_table(ng):
    """for each generator g: arrays (src, dst, sign) of the map x -> eta_g ^ x"""
    tabs = []
    N_ = 1 << ng
    for g in range(ng):
        src = [m for m in range(N_) if not m >> g & 1]
        dst = [m | (1 << g) for m in src]
        sign = [(-1) ** bin(m & ((1 << g) - 1)).count("1") for m in src]
        tabs.append((np.array(src), np.array(dst), np.array(sign, dtype=np.int64)))
    return tabs


def deriv_table(ng):
    """x -> d/d eta_g x (left derivative)"""
    tabs = []
    N_ = 1 << ng
    for g in range(ng):
        src = [m for m in range(N_) if m >> g & 1]
        dst = [m & ~(1 << g) for m in src]
        sign = [(-1) ** bin(m & ((1 << g) - 1)).count("1") for m in src]
        tabs.append((np.array(src), np.array(dst), np.array(sign, dtype=np.int64)))
    return tabs

# ---------------------------------------------------------------------------------------------- kinematics


class Point:
    """one random evaluation point: kinematics, little-group spinors z_i, ghost values.  Built over Q, then reduced
       to integers mod P; all chains are evaluated in F_P."""
    def __init__(self, n, rng, ps=None, lams=None, zs=None, eps=None, _mod=None):
        self.n = n
        if _mod is not None:
            (self.s2, self.lamcol, self.zs, self.eps, self.u, self.PS) = _mod
            return
        ps = ps if ps is not None else momenta(n, rng)
        lams = lams if lams is not None else [spinors(p) for p in ps]
        zs = zs if zs is not None else [[rand_fr(rng), rand_fr(rng)] for _ in range(n)]
        eps = eps if eps is not None else [[rand_fr(rng) for _ in range(4)] for _ in range(2)]
        self.s2 = [[modint(2 * dot(ps[i], ps[j])) for j in range(n)] for i in range(n)]
        self.zs = [[modint(x) for x in z] for z in zs]
        self.eps = [[modint(x) for x in e] for e in eps]
        self.lamcol = [[[modint(lam[A][a]) for A in range(4)] for a in range(2)] for lam in lams]
        self.u = [[(lc[0][A] * z[0] + lc[1][A] * z[1]) % P for A in range(4)] for lc, z in zip(self.lamcol, self.zs)]
        self.PS = [[[modint(x) for x in row] for row in slash(p)] for p in ps]

    def permuted(self, sigma):
        """the point with legs relabelled: new leg i = old leg sigma[i]"""
        n = self.n
        return Point(n, None, _mod=([[self.s2[sigma[i]][sigma[j]] for j in range(n)] for i in range(n)],
                                    [self.lamcol[s] for s in sigma], [self.zs[s] for s in sigma], self.eps,
                                    [self.u[s] for s in sigma], [self.PS[s] for s in sigma]))

    # chains  <x| p_k1 ... |y>  with Omega = [[0,0,0,1],[0,0,1,0],[0,-1,0,0],[-1,0,0,0]]
    def chain(self, x, ks, y):
        v = y
        for k in reversed(ks):
            Mk = self.PS[k]
            v = [(Mk[a][0] * v[0] + Mk[a][1] * v[1] + Mk[a][2] * v[2] + Mk[a][3] * v[3]) % P for a in range(4)]
        return (x[0] * v[3] + x[1] * v[2] - x[2] * v[1] - x[3] * v[0]) % P


assert OMEGA == [[0, 0, 0, 1], [0, 0, 1, 0], [0, -1, 0, 0], [-1, 0, 0, 0]]


def interior(n, i, j):
    """canonical interior momenta for a chain between legs i and j (i != j): the smallest other label"""
    return min(k for k in range(n) if k not in (i, j))


def two_others(n, i):
    o = [k for k in range(n) if k != i]
    return o[0], o[1]

# ---------------------------------------------------------------------------------------------- generators (n = 4)


def generator_value(pt, name):
    """value of a generator at the point: ('num', int) or ('gr', dict mask->int).  Grassmann generator index of
       eta_{i a} is 2 i + a."""
    n = pt.n
    kind = name[0]
    if kind == "s":                                   # ('s', i, j): 2 p_i.p_j
        return ("num", pt.s2[name[1]][name[2]])
    if kind == "a":                                   # <u_i u_j>
        _, i, j = name
        return ("num", (pt.chain(pt.u[i], [], pt.u[j])))
    if kind == "ap":                                  # <u_i| p_k |u_j>
        _, i, j = name
        return ("num", (pt.chain(pt.u[i], [interior(n, i, j)], pt.u[j])))
    if kind == "g":                                   # <u_i| p_j p_k |u_i>
        _, i = name
        j, k = two_others(n, i)
        return ("num", (pt.chain(pt.u[i], [j, k], pt.u[i])))
    if kind == "qu":                                  # <eps_e| ... |u_i>
        _, e, i, t = name
        j, k = two_others(n, i)
        ks = [[], [j], [k], [j, k]][t]
        return ("num", (pt.chain(pt.eps[e], ks, pt.u[i])))
    if kind == "b":                                   # <theta_i u_j>
        _, i, j = name
        return ("gr", {1 << (2 * i + a): (pt.chain(pt.lamcol[i][a], [], pt.u[j])) for a in range(2)})
    if kind == "bp":
        _, i, j = name
        return ("gr", {1 << (2 * i + a): (pt.chain(pt.lamcol[i][a], [interior(n, i, j)], pt.u[j])) for a in range(2)})
    if kind == "gp":                                  # <theta_i| p_j p_k |u_i>
        _, i = name
        j, k = two_others(n, i)
        return ("gr", {1 << (2 * i + a): (pt.chain(pt.lamcol[i][a], [j, k], pt.u[i])) for a in range(2)})
    if kind == "e":                                   # z_i . eta_i = z_0 eta_1 - z_1 eta_0
        _, i = name
        return ("gr", {1 << (2 * i + 1): pt.zs[i][0], 1 << (2 * i): (-pt.zs[i][1]) % P})
    if kind == "f":                                   # eta_i0 eta_i1
        _, i = name
        return ("gr", {(1 << (2 * i)) | (1 << (2 * i + 1)): 1})
    if kind in ("c", "cp"):                           # <theta_i theta_j>, <theta_i| p_k |theta_j>,  i < j
        _, i, j = name
        ks = [] if kind == "c" else [interior(n, i, j)]
        out = {}
        for a in range(2):
            for b in range(2):
                out[(1 << (2 * i + a)) | (1 << (2 * j + b))] = (pt.chain(pt.lamcol[i][a], ks, pt.lamcol[j][b]))
        return ("gr", out)
    if kind == "qt":                                  # <eps_e| ... |theta_i>
        _, e, i, t = name
        j, k = two_others(n, i)
        ks = [[], [j], [k], [j, k]][t]
        return ("gr", {1 << (2 * i + a): (pt.chain(pt.eps[e], ks, pt.lamcol[i][a])) for a in range(2)})
    raise ValueError(name)


GR_KINDS = ("b", "bp", "gp", "e", "f", "c", "cp", "qt")

# ---------------------------------------------------------------------------------------------- monomials

LEG_TYPES = {0: dict(u=3, t=0, extra=None, k=0),       # psi^1 : u^3
             1: dict(u=3, t=1, extra=None, k=1),       # graviton-type: u^3 theta
             2: dict(u=2, t=0, extra="e", k=1),        # vector-type: u^2 (z.eta)
             3: dict(u=3, t=0, extra="f", k=2)}        # psi^2 : u^3 (eta.eta)


def matchings(ends):
    """all perfect matchings of a sorted multiset of ends, as sorted tuples of pairs; pairs within one leg are
       allowed only for (u_i, u_i) and (t_i, u_i)"""
    seen = set()

    def rec(rest, acc):
        if not rest:
            seen.add(tuple(sorted(acc)))
            return
        first = rest[0]
        tried = set()
        for idx in range(1, len(rest)):
            other = rest[idx]
            if other in tried:
                continue
            tried.add(other)
            if not allowed_pair(first, other):
                continue
            rec(rest[1:idx] + rest[idx + 1:], acc + [tuple(sorted((first, other)))])
    rec(list(ends), [])
    return seen


def allowed_pair(x, y):
    (kx, ix), (ky, iy) = x, y
    if kx == "q" and ky == "q":
        return False
    if kx == "q" or ky == "q":
        return True
    if ix == iy:
        return not (kx == "t" and ky == "t")
    return True


def pair_options(n, x, y):
    """list of (generator name, number of interior momenta) for a pair of ends"""
    (kx, ix), (ky, iy) = sorted((x, y))
    # after sorting: kinds ordered 'q' < 't' < 'u'
    if kx == "q":
        e = ix
        base = "qu" if ky == "u" else "qt"
        return [((base, e, iy, t), [0, 1, 1, 2][t]) for t in range(4)]
    if kx == "t" and ky == "t":
        return [(("c", ix, iy), 0), (("cp", ix, iy), 1)]
    if kx == "t" and ky == "u":
        if ix == iy:
            return [(("gp", ix), 2)]
        return [(("b", ix, iy), 0), (("bp", ix, iy), 1)]
    # u, u
    if ix == iy:
        return [(("g", ix), 2)]
    return [(("a", ix, iy), 0), (("ap", ix, iy), 1)]


def monomials(n, types, ghost, D_fields, mandel):
    """all monomials for the leg types (tuple of keys of LEG_TYPES), ghost in (None, 0, 1), total field spinor
       degree D_fields = (number of spinor ends on the legs) + 2 (interior momenta) + 4 (Mandelstam factors).  mandel: list of generator names for the independent Mandelstam invariants.
       A monomial is a sorted tuple of (generator name, power)."""
    ends = []
    extras = []
    for i, T in enumerate(types):
        lt = LEG_TYPES[T]
        ends += [("u", i)] * lt["u"] + [("t", i)] * lt["t"]
        if lt["extra"]:
            extras.append((lt["extra"], i))
    nf = len(ends)
    if ghost is not None:
        ends.append(("q", ghost))
    if len(ends) % 2:
        return []
    rem = D_fields - nf
    if rem < 0 or rem % 2:
        return []
    m = rem // 2
    out = set()
    for match in matchings(sorted(ends)):
        opts = [pair_options(n, x, y) for (x, y) in match]
        for choice in itertools.product(*opts):
            used = sum(c for _, c in choice)
            left = m - used
            # a Mandelstam invariant is quadratic in the momenta: it costs two units, an interior momentum one
            if left < 0 or left % 2:
                continue
            gens = [g for g, _ in choice] + extras
            for powers in itertools.combinations_with_replacement(range(len(mandel)), left // 2):
                full = gens + [mandel[q] for q in powers]
                cnt = {}
                for g in full:
                    cnt[g] = cnt.get(g, 0) + 1
                # a Grassmann generator squared vanishes
                if any(v > 1 and g[0] in GR_KINDS for g, v in cnt.items()):
                    continue
                out.add(tuple(sorted(cnt.items())))
    return sorted(out)

# ---------------------------------------------------------------------------------------------- evaluation


class Evaluator:
    """precompiled evaluation of a list of monomials on the Grassmann components `comp_masks`"""
    def __init__(self, monos, comp_masks):
        self.monos = monos
        self.comp_masks = comp_masks
        self.idx = {m: r for r, m in enumerate(comp_masks)}
        gens = {}
        words = {}
        rows = []
        self.mono_word = np.zeros(len(monos), dtype=np.int64)
        L = 0
        for c, mono in enumerate(monos):
            sc = []
            gw = []
            for name, pw in mono:
                if name[0] in GR_KINDS:
                    gw.append(name)
                else:
                    if name not in gens:
                        gens[name] = len(gens)
                    sc += [gens[name]] * pw
            gw = tuple(gw)
            if gw not in words:
                words[gw] = len(words)
            self.mono_word[c] = words[gw]
            rows.append(sc)
            L = max(L, len(sc))
        self.gens = list(gens)
        one = len(self.gens)
        self.scal_idx = np.full((len(monos), max(L, 1)), one, dtype=np.int64)
        for c, sc in enumerate(rows):
            self.scal_idx[c, :len(sc)] = sc
        self.words = list(words)

    def __call__(self, pt):
        vals = np.array([generator_value(pt, g)[1] for g in self.gens] + [1], dtype=np.int64)
        scal = np.ones(len(self.monos), dtype=np.int64)
        for l in range(self.scal_idx.shape[1]):
            scal = (scal * vals[self.scal_idx[:, l]]) % P
        grv = {}
        WV = np.zeros((len(self.words), len(self.comp_masks)), dtype=np.int64)
        for w, word in enumerate(self.words):
            acc = {0: 1}
            for name in word:
                if name not in grv:
                    grv[name] = generator_value(pt, name)[1]
                acc = Gr.mul(acc, grv[name])
                if not acc:
                    break
            for mask, v in acc.items():
                r = self.idx.get(mask)
                if r is not None:
                    WV[w, r] = v
        return (WV[self.mono_word].T * scal[None, :]) % P


def eval_monomials(pt, monos, comp_masks, gr=None):
    """matrix (len(comp_masks) x len(monos)) of the Grassmann components of the monomials at the point"""
    return Evaluator(monos, comp_masks)(pt)


def masks_with_pattern(n, pattern):
    """component masks with eta-degree pattern[i] on leg i"""
    per_leg = []
    for i, k in enumerate(pattern):
        opts = {0: [0], 1: [1 << (2 * i), 1 << (2 * i + 1)], 2: [(1 << (2 * i)) | (1 << (2 * i + 1))]}[k]
        per_leg.append(opts)
    return [sum(c) for c in itertools.product(*per_leg)]


def masks_of_degree(n, k):
    return [m for m in range(1 << (2 * n)) if bin(m).count("1") == k]


class QOp:
    """the differential Q at a point, as a matrix acting on full Grassmann vectors (length 2^(2n))"""
    def __init__(self, n):
        self.n = n
        self.W = wedge_table(2 * n)
        self.Dr = deriv_table(2 * n)

    def apply(self, pt, X):
        """X: array (2^(2n), ncols) -> Q X (same shape); ghosts are the numeric values stored in the point"""
        n = self.n
        out = np.zeros_like(X)
        for i in range(n):
            for a in range(2):
                c1 = (pt.chain(pt.eps[0], [], pt.lamcol[i][a]))
                if c1:
                    src, dst, sign = self.W[2 * i + a]
                    out[dst] = (out[dst] + (X[src] * ((sign * c1) % P)[:, None]) % P) % P
                b = 1 - a
                c2 = (pt.chain(pt.eps[1], [], pt.lamcol[i][a]) * ((0, 1), (-1, 0))[a][b]) % P
                if c2:
                    src, dst, sign = self.Dr[2 * i + b]
                    out[dst] = (out[dst] + (X[src] * ((sign * c2) % P)[:, None]) % P) % P
        return out
