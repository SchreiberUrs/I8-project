"""
onshelln.py -- polynomial on-shell tensors of the five-dimensional minimal supergravity multiplet at n = 4 or 5
points: generator list, monomial enumeration and vectorized evaluation over the prime field F_P.

Model (as in stage 2, onshell4.py).  A local n-point tensor built from linearized curvatures and their derivatives
is a polynomial in lambda_i^{A a}, z_i (cubic), eta_i (Grassmann) and the ghosts, invariant under
Sp(4) x prod_i SL(2)_i.  By the first fundamental theorems it is a polynomial in complete contractions of
    u_i = lambda_i z_i,   theta_i = lambda_i eta_i,   p_i = lambda_i lambda_i,   (z_i . eta_i),   (eta_i . eta_i),
and the ghost spinors, with all spinor indices contracted by Omega.

Reduction of chains  <x| p_k1 ... p_kr |y>  (x on leg i or a ghost, y on leg j):
  * p_j next to y vanishes, p_i next to x vanishes; a momentum can be moved through its neighbours at the cost of
    Mandelstam invariants times shorter chains; p^2 = 0.  So the interior is an ordered product of distinct momenta.
  * momentum conservation removes one more momentum (the largest remaining label; CONVENTION = 1 removes the
    smallest instead, which gives a different spanning set of the same space, used as a check in script 61).
  This leaves, with `free` = the labels different from the end legs, minus the largest:
      i != j           : all increasing subsets of free  (n = 4: 2 options, n = 5: 4 options)
      i == j (u, u)    : subsets of size 2 or 3  (Omega gamma^(k) is antisymmetric for k = 0, 1 and <u|..|u> vanishes)
      i == j (theta,u) : subsets of size 2 or 3  (size 0 vanishes, size 1 equals a Mandelstam times (z.eta))
      ghost to leg i   : all increasing subsets of the n-2 free labels  (n = 4: 4 options, n = 5: 8 options)
  * closed chains reduce to Mandelstam invariants: the trace of five momenta is the epsilon tensor contracted with
    five momenta, which vanishes on n - 1 <= 4 independent momenta.
The list is a spanning set, not a basis: remaining linear relations are found numerically.

Generator names
    ('s', i, j)            2 p_i.p_j
    ('a', i, j, ks)        <u_i| ks |u_j>,  i < j
    ('g', i, ks)           <u_i| ks |u_i>
    ('b', i, j, ks)        <theta_i| ks |u_j>,  i != j
    ('gp', i, ks)          <theta_i| ks |u_i>
    ('c', i, j, ks)        <theta_i| ks |theta_j>,  i < j
    ('qu', e, i, ks)       <eps_e| ks |u_i>
    ('qt', e, i, ks)       <eps_e| ks |theta_i>
    ('e', i)               z_i . eta_i = z_0 eta_1 - z_1 eta_0
    ('f', i)               eta_i0 eta_i1
A monomial is a sorted tuple of (generator name, power); as an element of the Grassmann algebra it is the product of
its generators in that order.
"""
import itertools
import numpy as np
from lib5d import *
from onshell4 import Point, Gr, modint, wedge_table, deriv_table, QOp, masks_with_pattern, masks_of_degree, matchings

P = P_DEFAULT
GR_KINDS = ("b", "gp", "e", "f", "c", "qt")
LEG_TYPES = {0: dict(u=3, t=0, extra=None, k=0),       # psi^1 : u^3
             1: dict(u=3, t=1, extra=None, k=1),       # graviton-type: u^3 theta
             2: dict(u=2, t=0, extra="e", k=1),        # vector-type: u^2 (z.eta)
             3: dict(u=3, t=0, extra="f", k=2)}        # psi^2 : u^3 (eta.eta)
K_TYPES = {0: [0], 1: [1, 2], 2: [3]}


CONVENTION = 0      # which momentum is removed by momentum conservation: 0 the largest remaining label, 1 the smallest


def _drop(lst):
    return lst[:-1] if CONVENTION == 0 else lst[1:]


def free_between(n, i, j):
    return _drop([k for k in range(n) if k not in (i, j)])


def free_of(n, i):
    return _drop([k for k in range(n) if k != i])


def subsets(lst):
    out = []
    for r in range(len(lst) + 1):
        out += list(itertools.combinations(lst, r))
    return out


def mandelstams(n):
    """n(n-3)/2 independent invariants: the pairs among the first n-1 legs, minus the last pair"""
    if CONVENTION == 0:
        pairs = [(i, j) for i in range(n - 1) for j in range(i + 1, n - 1)]
        return [("s", i, j) for (i, j) in pairs[:-1]]
    pairs = [(i, j) for i in range(1, n) for j in range(i + 1, n)]
    return [("s", i, j) for (i, j) in pairs[1:]]


def pair_options(n, x, y):
    """list of (generator name, number of interior momenta) for a pair of ends; ends are ('q', ghost), ('t', leg),
       ('u', leg)"""
    (kx, ix), (ky, iy) = sorted((x, y))
    if kx == "q":
        base = "qu" if ky == "u" else "qt"
        return [((base, ix, iy, ks), len(ks)) for ks in subsets(free_of(n, iy))]
    if kx == "t" and ky == "t":
        return [(("c", ix, iy, ks), len(ks)) for ks in subsets(free_between(n, ix, iy))]
    if kx == "t" and ky == "u":
        if ix == iy:
            return [(("gp", ix, ks), len(ks)) for ks in subsets(free_of(n, ix)) if len(ks) in (2, 3)]
        return [(("b", ix, iy, ks), len(ks)) for ks in subsets(free_between(n, ix, iy))]
    if ix == iy:
        return [(("g", ix, ks), len(ks)) for ks in subsets(free_of(n, ix)) if len(ks) in (2, 3)]
    return [(("a", ix, iy, ks), len(ks)) for ks in subsets(free_between(n, ix, iy))]


def monomials(n, types, ghost, D_fields, mandel=None):
    """all monomials for the leg types (tuple of keys of LEG_TYPES), ghost in (None, 0, 1), of total spinor degree
       D_fields = (number of spinor ends on the legs) + 2 (interior momenta) + 4 (Mandelstam factors)."""
    mandel = mandelstams(n) if mandel is None else mandel
    ends, extras = [], []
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
    budget0 = rem // 2
    out = set()
    for match in matchings(sorted(ends)):
        opts = [pair_options(n, x, y) for (x, y) in match]
        mins = [min(c for _, c in o) for o in opts]
        suffix = [0] * (len(opts) + 1)
        for q in range(len(opts) - 1, -1, -1):
            suffix[q] = suffix[q + 1] + mins[q]
        if suffix[0] > budget0:
            continue

        def rec(idx, budget, chosen):
            if idx == len(opts):
                if budget % 2:
                    return
                for powers in itertools.combinations_with_replacement(range(len(mandel)), budget // 2):
                    cnt = {}
                    for g in chosen + extras + [mandel[q] for q in powers]:
                        cnt[g] = cnt.get(g, 0) + 1
                    if any(v > 1 and g[0] in GR_KINDS for g, v in cnt.items()):
                        continue
                    out.add(tuple(sorted(cnt.items())))
                return
            for g, c in opts[idx]:
                if c + suffix[idx + 1] <= budget:
                    rec(idx + 1, budget - c, chosen + [g])
        rec(0, budget0, [])
    return sorted(out)


def pattern_monomials(n, pattern, ghost, D_fields):
    monos = []
    for types in itertools.product(*[K_TYPES[k] for k in pattern]):
        monos += monomials(n, types, ghost, D_fields)
    return monos

# ---------------------------------------------------------------------------------------------- evaluation


def generator_value(pt, name):
    """reference implementation: ('num', int) or ('gr', dict mask -> int); eta_{i a} has Grassmann index 2 i + a"""
    kind = name[0]
    if kind == "s":
        return ("num", pt.s2[name[1]][name[2]])
    if kind == "a":
        _, i, j, ks = name
        return ("num", pt.chain(pt.u[i], list(ks), pt.u[j]))
    if kind == "g":
        _, i, ks = name
        return ("num", pt.chain(pt.u[i], list(ks), pt.u[i]))
    if kind == "qu":
        _, e, i, ks = name
        return ("num", pt.chain(pt.eps[e], list(ks), pt.u[i]))
    if kind == "b":
        _, i, j, ks = name
        return ("gr", {1 << (2 * i + a): pt.chain(pt.lamcol[i][a], list(ks), pt.u[j]) for a in range(2)})
    if kind == "gp":
        _, i, ks = name
        return ("gr", {1 << (2 * i + a): pt.chain(pt.lamcol[i][a], list(ks), pt.u[i]) for a in range(2)})
    if kind == "e":
        _, i = name
        return ("gr", {1 << (2 * i + 1): pt.zs[i][0], 1 << (2 * i): (-pt.zs[i][1]) % P})
    if kind == "f":
        _, i = name
        return ("gr", {(1 << (2 * i)) | (1 << (2 * i + 1)): 1})
    if kind == "c":
        _, i, j, ks = name
        return ("gr", {(1 << (2 * i + a)) | (1 << (2 * j + b)): pt.chain(pt.lamcol[i][a], list(ks), pt.lamcol[j][b])
                       for a in range(2) for b in range(2)})
    if kind == "qt":
        _, e, i, ks = name
        return ("gr", {1 << (2 * i + a): pt.chain(pt.eps[e], list(ks), pt.lamcol[i][a]) for a in range(2)})
    raise ValueError(name)


def reference_eval(pt, monos, comp_masks):
    """slow evaluation through the Grassmann algebra; used only to validate Evaluator"""
    idx = {m: r for r, m in enumerate(comp_masks)}
    V = np.zeros((len(comp_masks), len(monos)), dtype=np.int64)
    for c, mono in enumerate(monos):
        num, acc = 1, {0: 1}
        for name, pw in mono:
            kind, val = generator_value(pt, name)
            if kind == "num":
                num = num * pow(val, pw, P) % P
            else:
                for _ in range(pw):
                    acc = Gr.mul(acc, val)
        for mask, v in acc.items():
            if mask in idx:
                V[idx[mask], c] = v * num % P
    return V


def _eta_legs(name):
    """the legs of the eta's carried by a Grassmann generator, in the order they stand in it; f counts as an even
       block and is left out"""
    kind = name[0]
    if kind in ("b", "gp"):
        return [name[1]]
    if kind == "e":
        return [name[1]]
    if kind == "qt":
        return [name[2]]
    if kind == "c":
        return [name[1], name[2]]
    return []


class Evaluator:
    """vectorized evaluation of monomials of one eta-degree pattern.  On the component eta_{0 a_0} ... eta_{n-1 a_{n-1}}
       (legs with eta-degree one carry an index a_i, legs with eta-degree two carry eta_i0 eta_i1) every Grassmann
       generator takes a numerical value, and the monomial is their product times a sign that sorts the eta's."""
    def __init__(self, n, monos, pattern):
        self.n, self.monos, self.pattern = n, monos, tuple(pattern)
        self.comp_masks = masks_with_pattern(n, pattern)
        # a-indices of the components: A[comp][leg]
        self.A = np.zeros((len(self.comp_masks), n), dtype=np.int64)
        for r, mask in enumerate(self.comp_masks):
            for i in range(n):
                if pattern[i] == 1:
                    self.A[r, i] = 1 if mask >> (2 * i + 1) & 1 else 0
        sg, gg, words = {}, {}, {}
        srow, self.mono_word = [], np.zeros(len(monos), dtype=np.int64)
        wrow, wsign = [], []
        for c, mono in enumerate(monos):
            sc, gw = [], []
            for name, pw in mono:
                if name[0] in GR_KINDS:
                    gw.append(name)
                else:
                    sc += [sg.setdefault(name, len(sg))] * pw
            gw = tuple(gw)
            if gw not in words:
                words[gw] = len(words)
                legs = [l for name in gw for l in _eta_legs(name)]
                wsign.append(perm_sign(legs) if len(legs) > 1 else 1)
                wrow.append([gg.setdefault(name, len(gg)) for name in gw])
            self.mono_word[c] = words[gw]
            srow.append(sc)
        self.sgens, self.ggens = list(sg), list(gg)
        Ls = max([len(r) for r in srow] + [1])
        self.sidx = np.full((len(monos), Ls), len(self.sgens), dtype=np.int64)
        for c, r in enumerate(srow):
            self.sidx[c, :len(r)] = r
        Lg = max([len(r) for r in wrow] + [1])
        self.widx = np.full((len(wrow), Lg), len(self.ggens), dtype=np.int64)
        for w, r in enumerate(wrow):
            self.widx[w, :len(r)] = r
        self.wsign = np.array(wsign, dtype=np.int64) % P
        self.nwords = len(wrow)

    def __call__(self, pt):
        A = self.A
        svals = np.array([generator_value(pt, g)[1] for g in self.sgens] + [1], dtype=np.int64)
        scal = np.ones(len(self.monos), dtype=np.int64)
        for l in range(self.sidx.shape[1]):
            scal = (scal * svals[self.sidx[:, l]]) % P
        G = np.ones((A.shape[0], len(self.ggens) + 1), dtype=np.int64)
        for q, name in enumerate(self.ggens):
            kind = name[0]
            if kind == "f":
                continue
            if kind == "e":
                i = name[1]
                tab = np.array([(-pt.zs[i][1]) % P, pt.zs[i][0]], dtype=np.int64)
                G[:, q] = tab[A[:, i]]
            elif kind == "b":
                _, i, j, ks = name
                tab = np.array([pt.chain(pt.lamcol[i][a], list(ks), pt.u[j]) for a in range(2)], dtype=np.int64)
                G[:, q] = tab[A[:, i]]
            elif kind == "gp":
                _, i, ks = name
                tab = np.array([pt.chain(pt.lamcol[i][a], list(ks), pt.u[i]) for a in range(2)], dtype=np.int64)
                G[:, q] = tab[A[:, i]]
            elif kind == "qt":
                _, e, i, ks = name
                tab = np.array([pt.chain(pt.eps[e], list(ks), pt.lamcol[i][a]) for a in range(2)], dtype=np.int64)
                G[:, q] = tab[A[:, i]]
            elif kind == "c":
                _, i, j, ks = name
                tab = np.array([[pt.chain(pt.lamcol[i][a], list(ks), pt.lamcol[j][b]) for b in range(2)]
                                for a in range(2)], dtype=np.int64)
                G[:, q] = tab[A[:, i], A[:, j]]
        WV = np.tile(self.wsign[None, :], (A.shape[0], 1))
        for l in range(self.widx.shape[1]):
            WV = (WV * G[:, self.widx[:, l]]) % P
        return (WV[:, self.mono_word] * scal[None, :]) % P
