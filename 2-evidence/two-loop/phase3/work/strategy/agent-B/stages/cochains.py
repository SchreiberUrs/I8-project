#!/usr/bin/env python3
"""Cochains of E(5,10) on Fourier modes as functions on the shifted algebra, and their antibracket.

Strategy agent B, I8 project, stage S0b (FOLLOWUP-007).  Imported by the other scripts of stages/.

Conventions (those of night/ambiguity_blocks.py and night/cohomology_total.py):
  - a form leg is F = (k, a): the closed two-form k ^ a exp(k.y) with potential a exp(k.y);
    a vector leg is V = (k, x): the divergence-free vector field x exp(k.y), x.k = 0;
  - a cochain of type (nF, nV) is a function f(F_1..F_nF; V_1..V_nV) on configurations of total
    momentum zero, symmetric in the forms and antisymmetric in the vectors;
  - configurations are tuples cfg = (kF, aF, kV, xV) of arrays (B, n, 5) modulo the prime P.

Pairing.  <V(-q, x), F(q, a)> = x.a  (well defined because x.q = 0 and a is defined modulo q).

Antibracket.  A cochain is a function on the shifted space: forms are even coordinates, vectors
odd ones.  With dual bases x_i of the kernel of q and a^i of covectors modulo q (x_i.a^j = delta; in the code
x_i = q_p e_i - q_i e_p and a^i = e_i / q_p for a component q_p != 0, chosen per configuration),
    B(f, g)(F; V) = sum over splittings of the forms (A | B) and of the vectors (S | T)
                    sign(S, T) * sum_i f(F_A, F(q, a^i); V_S) * g(F_B; V(-q, x_i), V_T),
where q is minus the momentum of the legs of f, the inserted form is the last form of f and the
inserted vector the first vector of g, and sign(S, T) is the sign of the shuffle.  For cochains
f, g with numbers of vectors vf, vg the bracket is
    (f, g) = B(f, g) + (-1)^(vf vg ... )  -- only the two cases needed are used:
    (c3, f) = B(c3, f) + (-1)^vf B(f, c3)        [c3 the cubic; this must be the differential]
    (S, S)/2 = B(S, S)                           [S even: the master equation]
The cubic, in the same normalization:
    c3(F; V1, V2)   = <[V1, V2], F> = (x1.k2)(x2.a) - (x2.k1)(x1.a)
    c3(F1, F2, F3)  = det(a1, k2, a2, k3, a3)    [the vector Z with i_Z vol = F2 ^ F3, paired with F1]
"""
import os, sys
from itertools import combinations
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "night"))
import ambiguity_a0 as A0
from ambiguity_blocks import Block, rand_cfg, P
from ambiguity_a2 import det5
from positive_dims import PositiveBlock

E5 = np.eye(5, dtype=np.int64)
psign = A0.perm_sign

def inv_mod(v):
    """elementwise inverse modulo P (Fermat), int64 arrays, reducing after every product"""
    v = np.asarray(v, dtype=np.int64) % P; r = np.ones_like(v); e = P - 2; b = v.copy()
    while e:
        if e & 1: r = r * b % P
        b = b * b % P; e >>= 1
    return r

def dotp(u, v): return (u * v % P).sum(axis=-1) % P

def merge(basis, coef):
    """one term list for sum_i coef_i * basis_i  (basis elements are term lists (c, xs, keys))"""
    acc = {}
    for c, terms in zip(coef, basis):
        c = int(c) % P
        if not c: continue
        for (t, xs, keys) in terms:
            key = (xs, keys); acc[key] = (acc.get(key, 0) + c * t) % P
    return [(c, k[0], k[1]) for k, c in acc.items() if c]

def fast_eval(blk, terms, cfg):
    """the same value as blk.eval(terms, blk.tables(cfg)); the tables are stored with the configuration
    index last, so that every factor of a term is a contiguous array (large batches are much faster)"""
    kF, aF, kV, xV = cfg; B = kF.shape[0]
    cov = np.concatenate([kF, kV, aF], axis=1)
    if blk.nV:
        pair = np.ascontiguousarray(np.transpose(((xV[:, :, None, :] * cov[:, None, :, :]) % P).sum(axis=3) % P, (1, 2, 0)))   # [m, c, config]
    dets = np.empty((len(blk.sub5), B), dtype=np.int64)
    for s_, i in blk.sub5.items(): dets[i] = det5(cov[:, list(s_), :])
    tot = np.zeros(B, dtype=np.int64)
    for c, xs, keys in terms:
        if xs:
            v = pair[0, xs[0]] * (c % P) % P
            for m in range(1, len(xs)): v = v * pair[m, xs[m]] % P
            for k in keys: v = v * dets[k] % P
        else:
            v = dets[keys[0]] * (c % P) % P
            for k in keys[1:]: v = v * dets[k] % P
        tot += v                                  # v < 2^31 and fewer than 2^31 terms: no overflow
    assert len(terms) < (1 << 31)
    return tot % P

class Cochain:
    """a cochain given by blocks {nF: (Block, merged term list)}; total number of legs N"""
    def __init__(self, N): self.N = N; self.blocks = {}
    def add(self, blk, terms): self.blocks[blk.nF] = (blk, terms)
    def fun(self, a, scale=1):
        blk, terms = self.blocks[a]
        return lambda cfg: fast_eval(blk, terms, cfg) * (scale % P) % P
    def typ(self, a): return (a, self.N - a)
    def dump(self):
        return {"N": self.N, "blocks": {a: (blk.nF, blk.nV, blk.d, isinstance(blk, PositiveBlock), terms) for a, (blk, terms) in self.blocks.items()}}
    @staticmethod
    def load(d):
        c = Cochain(d["N"])
        for a, (nF, nV, deg, pos, terms) in d["blocks"].items():
            c.add((PositiveBlock if pos else Block)(nF, nV, deg), terms)
        return c

# ---------------------------------------------------------------- the cubic
def c3_12(cfg):
    kF, aF, kV, xV = cfg
    return (dotp(xV[:, 0], kV[:, 1]) * dotp(xV[:, 1], aF[:, 0]) - dotp(xV[:, 1], kV[:, 0]) * dotp(xV[:, 0], aF[:, 0])) % P
def c3_30(cfg):
    kF, aF, kV, xV = cfg
    return det5(np.stack([aF[:, 0], kF[:, 1], aF[:, 1], kF[:, 2], aF[:, 2]], axis=1))

# ---------------------------------------------------------------- stacked evaluation
def apply_list(f, lst, B):
    """lst: list of (sign, cfg) with equal shapes; returns sum_i sign_i f(cfg_i), one call of f"""
    if not lst: return np.zeros(B, dtype=np.int64)
    cat = tuple(np.concatenate([c[i] for _, c in lst], axis=0) for i in range(4))
    vals = f(cat).reshape(len(lst), B)
    tot = np.zeros(B, dtype=np.int64)
    for (s, _), v in zip(lst, vals): tot = (tot + s * v) % P
    return tot

def dV_list(cfg, nF, nV):
    """cfg of type (nF, nV + 1).  The configurations of type (nF, nV) and signs of delta_V (night conventions)."""
    kF, aF, kV, xV = cfg; out = []; m = nV + 1
    for i in range(m):
        for j in range(i + 1, m):
            a_ = dotp(xV[:, i], kV[:, j]); b_ = dotp(xV[:, j], kV[:, i])
            xm = (a_[:, None] * xV[:, j] - b_[:, None] * xV[:, i]) % P; km = (kV[:, i] + kV[:, j]) % P
            rest = [q for q in range(m) if q not in (i, j)]
            out.append(((-1) ** (i + j - 1), (kF, aF, np.concatenate([km[:, None], kV[:, rest]], axis=1), np.concatenate([xm[:, None], xV[:, rest]], axis=1))))
    for i in range(nF):
        for j in range(m):
            a_ = dotp(xV[:, j], kF[:, i]); b_ = dotp(xV[:, j], aF[:, i])
            am = (a_[:, None] * aF[:, i] - b_[:, None] * kF[:, i]) % P; km = (kF[:, i] + kV[:, j]) % P
            kF2 = kF.copy(); aF2 = aF.copy(); kF2[:, i] = km; aF2[:, i] = am
            rest = [q for q in range(m) if q != j]
            out.append(((-1) ** j, (kF2, aF2, kV[:, rest], xV[:, rest])))
    return out

def dF_list(cfg, nF, nV):
    """cfg of type (nF + 2, nV - 1).  The configurations of type (nF, nV) of delta_F (sign +, Z first)."""
    kF, aF, kV, xV = cfg; B = kF.shape[0]; out = []
    for i, j in combinations(range(nF + 2), 2):
        Z = np.stack([det5(np.stack([np.broadcast_to(E5[m], (B, 5)), kF[:, i], aF[:, i], kF[:, j], aF[:, j]], axis=1)) for m in range(5)], axis=1)
        kz = (kF[:, i] + kF[:, j]) % P
        rest = [q for q in range(nF + 2) if q not in (i, j)]
        out.append((1, (kF[:, rest], aF[:, rest], np.concatenate([kz[:, None], kV], axis=1), np.concatenate([Z[:, None], xV], axis=1))))
    return out

def delta_V(f, nF, nV):
    return lambda cfg: apply_list(f, dV_list(cfg, nF, nV), cfg[0].shape[0])
def delta_F(f, nF, nV):
    return lambda cfg: apply_list(f, dF_list(cfg, nF, nV), cfg[0].shape[0])

# ---------------------------------------------------------------- the antibracket
def sew(f, tf, g, tg, cheap=None, stats=None):
    """B(f, g): f of type tf = (af, vf) receives the internal form (last), g of type tg the internal vector (first).
    Returns a function on configurations of type (af - 1 + ag, vf + vg - 1); zero if af = 0 or vg = 0.
    cheap = "f" or "g": that factor is evaluated first and the other one only where it is nonzero
    (same value; it saves time on special configurations).  stats: optional list, receives (total, evaluated)."""
    af, vf = tf; ag, vg = tg
    nF = af - 1 + ag; nV = vf + vg - 1
    def h(cfg):
        kF, aF, kV, xV = cfg; B = kF.shape[0]
        if af == 0 or vg == 0: return np.zeros(B, dtype=np.int64)
        assert kF.shape[1] == nF and kV.shape[1] == nV
        fl, gl, sg = [], [], []
        for FA in combinations(range(nF), af - 1):
            FA = list(FA); FB = [i for i in range(nF) if i not in FA]
            for S in combinations(range(nV), vf):
                S = list(S); T = [m for m in range(nV) if m not in S]
                s = psign(S + T)
                q = (-(kF[:, FA].sum(axis=1) + kV[:, S].sum(axis=1))) % P          # momentum of the internal form of f
                assert (q != 0).any(axis=1).all(), "internal momentum zero"
                piv = (q != 0).argmax(axis=1); rows = np.arange(B)                   # first nonzero component, per configuration
                qp = q[rows, piv]; iqp = inv_mod(qp)
                Ep = E5[piv]                                                         # (B, 5): the basis vector e_p
                for i in range(5):                                                   # the term i = p vanishes: x_p = 0
                    a_int = (iqp[:, None] * E5[i][None, :]) % P                       # a^i = e_i / q_p
                    x_int = (qp[:, None] * E5[i][None, :] - q[:, i][:, None] * Ep) % P   # x_i = q_p e_i - q_i e_p,  x_i.q = 0,  x_i.a^j = delta_ij (i, j != p)
                    fl.append((1, (np.concatenate([kF[:, FA], q[:, None]], axis=1), np.concatenate([aF[:, FA], a_int[:, None]], axis=1), kV[:, S], xV[:, S])))
                    gl.append((1, (kF[:, FB], aF[:, FB], np.concatenate([((-q) % P)[:, None], kV[:, T]], axis=1), np.concatenate([x_int[:, None], xV[:, T]], axis=1))))
                    sg.append(s)
        n = len(sg)
        fc = tuple(np.concatenate([c[i] for _, c in fl], axis=0) for i in range(4))
        gc = tuple(np.concatenate([c[i] for _, c in gl], axis=0) for i in range(4))
        if cheap is None:
            fv = f(fc); gv = g(gc)
        else:
            first, second, c1, c2 = (f, g, fc, gc) if cheap == "f" else (g, f, gc, fc)
            v1 = first(c1); keep = np.nonzero(v1)[0]; v2 = np.zeros(n * B, dtype=np.int64)
            if len(keep): v2[keep] = second(tuple(a[keep] for a in c2))
            if stats is not None: stats.append((n * B, int(len(keep))))
            fv, gv = (v1, v2) if cheap == "f" else (v2, v1)
        fv = fv.reshape(n, B); gv = gv.reshape(n, B)
        tot = np.zeros(B, dtype=np.int64)
        for s, a_, b_ in zip(sg, fv, gv): tot = (tot + s * (a_ * b_ % P)) % P
        return tot
    return h

def add(*fs):
    def h(cfg):
        tot = 0
        for f in fs: tot = (tot + f(cfg)) % P
        return tot
    return h
