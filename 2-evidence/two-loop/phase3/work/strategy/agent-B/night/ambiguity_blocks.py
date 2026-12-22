#!/usr/bin/env python3
"""One-loop ambiguity space of the twisted model: all blocks, vector-field differential.

Strategy agent B, I8 project, night task (FOLLOWUP-004, item 1).

    python3 -B ambiguity_blocks.py check        delta_V delta_V = 0 on sample cochains (validation)
    python3 -B ambiguity_blocks.py 2            block a = 2:  H of delta_V at six legs
    python3 -B ambiguity_blocks.py 4            block a = 4
    python3 -B ambiguity_blocks.py 6            block a = 6

Setting.  Scalar cochains of E(5,10) on Fourier modes with total momentum zero: functions of
nF closed two-forms k_i ^ a_i and nV divergence-free vector fields x_m, SL(5)-invariant,
multilinear, symmetric in the forms and antisymmetric in the vectors.  A one-loop ambiguity
has six legs, an even number a of forms and d = 11 + a/2 momenta; a gauge parameter has five
legs and d = 10 + a/2.  The differential splits as delta = delta_V + delta_F, where delta_V
uses the brackets [vector, vector] and [vector, form] and keeps a, and delta_F uses
[form, form] and raises a by two.  The filtration by a gives the bound
    dim H  <=  sum over a of  dim H(delta_V; block a).
This script computes H(delta_V; block a) = ker(delta_V on six legs) / delta_V(five legs).

Cochains are spanned by monomials  prod_m (x_m . c_m) * prod of 5x5 determinants of covectors,
the covector slots being filled by momenta and by the pairs (k_i, a_i), antisymmetrized
(first fundamental theorem for SL(5)).  Spanning sets are found by random sampling of
monomials until the rank at random evaluation points is stable.  All arithmetic modulo a prime.
"""
import sys, time
from itertools import combinations, permutations, product
import numpy as np
import ambiguity_a0 as A0
from ambiguity_a2 import det5, pivot_columns, nullspace

import os
P = int(os.environ.get("I8_PRIME", "2147483629"))      # second prime used for the re-runs: 2147483587
psign = A0.perm_sign
rank = lambda M: A0.rank_mod(M, P)

class Block:
    def __init__(self, nF, nV, d):
        self.nF, self.nV, self.n = nF, nV, nF + nV
        self.ncov = self.n + nF
        slots = nF + d - nV                     # covector slots outside the pairings: a's + momenta - those paired with x
        assert slots % 5 == 0, "no invariants in this degree"
        self.nd = slots // 5; self.d = d
        self.sub5 = {s: i for i, s in enumerate(combinations(range(self.ncov), 5))}
        self.fperms = list(permutations(range(nF)))
        self.vperms = [(p, psign(p)) for p in permutations(range(nV))]
    def tables(self, cfg):
        kF, aF, kV, xV = cfg
        cov = np.concatenate([kF, kV, aF], axis=1)
        pair = ((xV[:, :, None, :] * cov[:, None, :, :]) % P).sum(axis=3) % P if self.nV else None
        dets = np.stack([det5(cov[:, list(s), :]) for s in self.sub5], axis=1)
        return pair, dets
    def base(self, t):                          # covector index of a token before any relabelling
        if t < self.ncov: return t
        i, isA = divmod(t - self.ncov, 2)
        return self.n + i if isA else i
    def random_mono(self, rng):
        nF, nV, n, nd = self.nF, self.nV, self.n, self.nd
        nslots = nV + 5 * nd
        while True:
            pos = rng.permutation(nslots)[:2 * nF]
            slots = [None] * nslots
            for t, q in zip(range(self.ncov, self.ncov + 2 * nF), pos): slots[int(q)] = t
            for q in range(nslots):
                if slots[q] is None: slots[q] = int(rng.integers(0, n))
            xt = slots[:nV]
            if any(xt[m] == nF + m for m in range(nV)): continue
            ds = [slots[nV + 5 * r: nV + 5 * r + 5] for r in range(nd)]
            if any(len({self.base(t) for t in dd}) < 5 for dd in ds): continue
            return (xt, ds)
    def sym_terms(self, mono):
        """graded symmetrization of a monomial: dict {(x-slots, det keys): coefficient}"""
        nF, nV, n, ncov = self.nF, self.nV, self.n, self.ncov
        xt, ds = mono
        where = {}
        for r, dd in enumerate(ds):
            for t in dd:
                if t >= ncov: where[t] = r
        for t in xt:
            if t >= ncov: where[t] = -1 - xt.index(t)
        split = [i for i in range(nF) if where[ncov + 2 * i] != where[ncov + 2 * i + 1] or where[ncov + 2 * i] < 0]
        acc = {}
        for fp in self.fperms:
            for vp, vs in self.vperms:
                for fl in product((0, 1), repeat=len(split)):
                    flip = dict(zip(split, fl))
                    def res(t):
                        if t < nF: return fp[t]
                        if t < n: return nF + vp[t - nF]
                        i, isA = divmod(t - ncov, 2)
                        isA ^= flip.get(i, 0)
                        return n + fp[i] if isA else fp[i]
                    sgn = vs * (-1) ** sum(fl)
                    xs = [0] * nV
                    for m in range(nV): xs[vp[m]] = res(xt[m])
                    keys = []; ok = True
                    for dd in ds:
                        idx = [res(t) for t in dd]
                        if len(set(idx)) < 5: ok = False; break
                        order = sorted(range(5), key=idx.__getitem__); sgn *= psign(order)
                        keys.append(self.sub5[tuple(sorted(idx))])
                    if not ok: continue
                    key = (tuple(xs), tuple(sorted(keys)))
                    acc[key] = acc.get(key, 0) + sgn
        return [(c, k[0], k[1]) for k, c in acc.items() if c]
    def eval(self, terms, tabs):
        pair, dets = tabs
        tot = np.zeros(dets.shape[0], dtype=np.int64)
        for c, xs, keys in terms:
            v = np.full(dets.shape[0], c % P, dtype=np.int64)
            for m, x in enumerate(xs): v = v * pair[:, m, x] % P
            for k in keys: v = v * dets[:, k] % P
            tot = (tot + v) % P
        return tot
    def span(self, rng, B, batch=120, patience=3, label=""):
        cfg = rand_cfg(rng, B, self.nF, self.nV); tabs = self.tables(cfg)
        cols, monos, r, stale, hist = [], [], 0, 0, []
        while stale < patience:
            for _ in range(batch):
                terms = self.sym_terms(self.random_mono(rng))
                if not terms: continue
                v = self.eval(terms, tabs)
                if v.any(): cols.append(v); monos.append(terms)
            rr = rank(np.stack(cols, axis=1)) if cols else 0
            stale = stale + 1 if rr == r else 0
            r = rr; hist.append((len(cols), r))
            assert r < B - 10, "increase the number of evaluation points"
            if not cols and len(hist) >= 2: break
        if not cols: return [], hist
        piv = pivot_columns(np.stack(cols, axis=1))
        return [monos[c] for c in piv], hist

def rand_cfg(rng, B, nF, nV):
    n = nF + nV
    k = rng.integers(1, P, size=(B, n, 5), dtype=np.int64); k[:, n - 1] = (-k[:, :n - 1].sum(axis=1)) % P
    a = rng.integers(1, P, size=(B, nF, 5), dtype=np.int64)
    x = rng.integers(1, P, size=(B, nV, 5), dtype=np.int64)
    kV = k[:, nF:]
    if nV:
        dot = (x[:, :, :4] * kV[:, :, :4] % P).sum(axis=2) % P
        inv = np.vectorize(lambda v: pow(int(v), P - 2, P))(kV[:, :, 4]).astype(np.int64)
        x[:, :, 4] = (-dot * inv) % P
    return k[:, :nF], a, kV, x

dotp = lambda u, v: (u * v % P).sum(axis=1) % P

def delta_V(f, nF, nV):
    """f: function on configurations with (nF, nV) legs.  Returns delta_V f on (nF, nV + 1) legs."""
    def g(cfg):
        kF, aF, kV, xV = cfg; tot = 0; m = nV + 1
        for i in range(m):                                   # vector-vector
            for j in range(i + 1, m):
                a_ = dotp(xV[:, i], kV[:, j]); b_ = dotp(xV[:, j], kV[:, i])
                xm = (a_[:, None] * xV[:, j] - b_[:, None] * xV[:, i]) % P; km = (kV[:, i] + kV[:, j]) % P
                rest = [q for q in range(m) if q not in (i, j)]
                val = f((kF, aF, np.concatenate([km[:, None], kV[:, rest]], axis=1), np.concatenate([xm[:, None], xV[:, rest]], axis=1)))
                tot = (tot + (-1) ** (i + j - 1) * val) % P
        for i in range(nF):                                  # form i, vector j:  L_V F, potential (x.k)a - (x.a)k
            for j in range(m):
                a_ = dotp(xV[:, j], kF[:, i]); b_ = dotp(xV[:, j], aF[:, i])
                am = (a_[:, None] * aF[:, i] - b_[:, None] * kF[:, i]) % P; km = (kF[:, i] + kV[:, j]) % P
                kF2 = kF.copy(); aF2 = aF.copy(); kF2[:, i] = km; aF2[:, i] = am
                rest = [q for q in range(m) if q != j]
                val = f((kF2, aF2, kV[:, rest], xV[:, rest]))
                tot = (tot + (-1) ** j * val) % P
        return tot
    return g

def run_check():
    rng = np.random.default_rng(5); worst = 0
    for (nF, nV, d) in ((2, 3, 11), (2, 4, 12), (4, 1, 12), (0, 6, 11)):
        blk = Block(nF, nV, d); n_ok = n_tot = 0
        for _ in range(4):
            terms = blk.sym_terms(blk.random_mono(rng))
            if not terms: continue
            f = lambda cfg, terms=terms, blk=blk: blk.eval(terms, blk.tables(cfg))
            # graded symmetry of f
            cfg = rand_cfg(rng, 6, nF, nV); v0 = f(cfg)
            if nV >= 2:
                kF, aF, kV, xV = cfg; kV2 = kV.copy(); xV2 = xV.copy(); kV2[:, [0, 1]] = kV2[:, [1, 0]]; xV2[:, [0, 1]] = xV2[:, [1, 0]]
                assert ((f((kF, aF, kV2, xV2)) + v0) % P == 0).all()
            if nF >= 2:
                kF, aF, kV, xV = cfg; kF2 = kF.copy(); aF2 = aF.copy(); kF2[:, [0, 1]] = kF2[:, [1, 0]]; aF2[:, [0, 1]] = aF2[:, [1, 0]]
                assert ((f((kF2, aF2, kV, xV)) - v0) % P == 0).all()
            dd = delta_V(delta_V(f, nF, nV), nF, nV + 1)
            val = dd(rand_cfg(rng, 6, nF, nV + 2)); one = delta_V(f, nF, nV)(rand_cfg(rng, 6, nF, nV + 1))
            n_tot += 1; n_ok += int(not val.any()); worst += int(not one.any())
        print("legs (%d forms, %d vectors), degree %d: delta_V delta_V f = 0 for %d of %d random symmetrized monomials" % (nF, nV, d, n_ok, n_tot))
    print("(monomials with delta_V f = 0 already, for which the check is empty: %d)" % worst)

def run_block(a):
    t0 = time.time(); rng = np.random.default_rng(100 + a)
    six = Block(a, 6 - a, 11 + a // 2)
    basis6, hist = six.span(rng, 900 if a < 6 else 700, label="six")
    D6 = len(basis6)
    print("block a = %d, six legs (%d forms, %d vectors), degree %d: dim C = %d; sampling %s   (%.0f s)"
          % (a, a, 6 - a, six.d, D6, hist[-4:], time.time() - t0), flush=True)
    if 6 - a + 1 >= 1:
        cfg7 = rand_cfg(rng, D6 + 40, a, 7 - a)
        Dm = np.stack([delta_V(lambda c, t=t: six.eval(t, six.tables(c)), a, 6 - a)(cfg7) for t in basis6], axis=1)
        rD = rank(Dm)
    print("  delta_V at seven legs: rank %d; dim ker delta_V = %d   (%.0f s)" % (rD, D6 - rD, time.time() - t0), flush=True)
    rB = 0
    if 5 - a >= 0:
        five = Block(a, 5 - a, 10 + a // 2)
        basis5, hist5 = five.span(rng, 500, label="five")
        if basis5:
            cfg6 = rand_cfg(rng, D6 + 40, a, 6 - a)
            Bm = np.stack([delta_V(lambda c, t=t: five.eval(t, five.tables(c)), a, 5 - a)(cfg6) for t in basis5], axis=1)
            rB = rank(Bm)
            # consistency: coboundaries lie in the span of C and are killed by delta_V
            Cv = np.stack([six.eval(t, six.tables(cfg6)) for t in basis6], axis=1)
            assert rank(np.concatenate([Cv, Bm], axis=1)) == D6, "coboundaries leave the sampled cochain space: the spanning set is incomplete"
        print("  five legs (%d forms, %d vectors), degree %d: dim C = %d; rank of delta_V into six legs = %d   (%.0f s)"
              % (a, 5 - a, five.d, len(basis5), rB, time.time() - t0), flush=True)
    else:
        print("  no five-leg cochains with %d forms" % a)
    print("  RESULT block a = %d:  dim H(delta_V) = %d - %d - %d = %d" % (a, D6, rD, rB, D6 - rD - rB))
    print("  seconds: %.0f" % (time.time() - t0))

if __name__ == "__main__":
    arg = sys.argv[1] if len(sys.argv) > 1 else "check"
    if arg == "check": run_check()
    else: run_block(int(arg))
