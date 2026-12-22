"""
ward4.py -- spaces of four-point polynomial tensors by eta-degree pattern, their antisymmetrization over the legs,
bases, and the ranks of the supersymmetry differential.  Driver functions for 40_ward_cohomology.py.

A basis element is a linear combination of monomials.  For large patterns the monomials are first compressed into
random block sums (each monomial enters exactly one block with a random nonzero coefficient); the span of the block
sums equals the span of the monomials unless a random linear map of rank >= dim drops rank, and the number of blocks is
kept at least 1.25 x the rank found.
"""
import math
import time
from onshell4 import *

N4 = 4
MAND = [("s", 0, 1), ("s", 0, 2)]
K_TYPES = {0: [0], 1: [1, 2], 2: [3]}
COMPRESS_ABOVE = 2500


def patterns(n, ktot):
    return [pat for pat in itertools.product(range(3), repeat=n) if sum(pat) == ktot]


def canonical_patterns(n, ktot):
    return sorted(set(tuple(sorted(p)) for p in patterns(n, ktot)))


def pattern_monomials(n, pattern, ghost, D_fields, mand=MAND):
    monos = []
    for types in itertools.product(*[K_TYPES[k] for k in pattern]):
        monos += monomials(n, types, ghost, D_fields, mand)
    return monos


def perm_tables(n):
    """for each permutation sigma of the legs: (sigma, sign of sigma, newmask, sign) with
       R_sigma: eta_{slot i, a} -> eta_{leg sigma(i), a}"""
    out = []
    ng = 2 * n
    for sigma in itertools.permutations(range(n)):
        newmask = np.zeros(1 << ng, dtype=np.int64)
        sgn = np.ones(1 << ng, dtype=np.int64)
        gmap = [2 * sigma[g // 2] + g % 2 for g in range(ng)]
        for m in range(1 << ng):
            bits = [g for g in range(ng) if m >> g & 1]
            img = [gmap[g] for g in bits]
            newmask[m] = sum(1 << g for g in img)
            sgn[m] = perm_sign(img) if len(img) > 1 else 1
        out.append((sigma, perm_sign(sigma), newmask, sgn))
    return out


class Block:
    """a family of linear combinations of the monomials of one eta-degree pattern:
       element b = sum over monomials m with blk[m] == b of coef[m] * m"""
    def __init__(self, n, pattern, monos, blk, coef, nb):
        self.n, self.pattern, self.monos, self.nb = n, pattern, monos, nb
        order = np.argsort(blk, kind="stable")
        self.order = order
        self.coef = np.array(coef, dtype=np.int64)[order]
        sb = np.array(blk)[order]
        self.starts = np.searchsorted(sb, np.arange(nb))
        assert len(set(sb.tolist())) == nb, "empty block"
        self.ev = Evaluator(monos, masks_with_pattern(n, pattern))

    def __call__(self, pt):
        V = self.ev(pt)                                              # (comps, monos)
        if self.nb == len(self.monos):
            return (V[:, self.order] * self.coef[None, :]) % P
        W = (V[:, self.order] * self.coef[None, :]) % P
        return np.add.reduceat(W, self.starts, axis=1) % P          # block sums: at most ~len/nb terms, each < P

    def restrict(self, keep):
        """the sub-family consisting of the listed elements"""
        keep = list(keep)
        new_index = {b: i for i, b in enumerate(keep)}
        sb = np.repeat(np.arange(self.nb), np.diff(np.append(self.starts, len(self.monos))))
        sel = [i for i, b in enumerate(sb) if int(b) in new_index]
        monos = [self.monos[int(self.order[i])] for i in sel]
        blk = [new_index[int(sb[i])] for i in sel]
        coef = [int(self.coef[i]) for i in sel]
        return Block(self.n, self.pattern, monos, blk, coef, len(keep))


def homogeneous(n, pattern, monos, D_fields, rng, t=3):
    """check that every monomial is homogeneous of degree D_fields in the lambda's: F(t lambda) = t^D F(lambda)"""
    ps = momenta(n, rng)
    lams = [spinors(p) for p in ps]
    zs = [[rand_fr(rng), rand_fr(rng)] for _ in range(n)]
    eps = [[rand_fr(rng) for _ in range(4)] for _ in range(2)]
    p1 = Point(n, None, ps=ps, lams=lams, zs=zs, eps=eps)
    p2 = Point(n, None, ps=[[t * t * x for x in p] for p in ps],
               lams=[[[t * x for x in row] for row in lam] for lam in lams], zs=zs, eps=eps)
    ev = Evaluator(monos, masks_with_pattern(n, pattern))
    V1, V2 = ev(p1), ev(p2)
    return bool(((V1 * pow(t, D_fields, P) - V2) % P == 0).all()) and bool(V1.any())


def sym_eval(n, base_pt, blocks, degree, ptabs):
    """antisymmetrized evaluation: columns = elements of the blocks (concatenated), rows = all masks of the given
       total eta-degree.  Sym(F)(X) = sum_sigma sgn(sigma) R_sigma[ F(sigma X) ]"""
    out_masks = masks_of_degree(n, degree)
    row_of = {m: r for r, m in enumerate(out_masks)}
    ncols = sum(b.nb for b in blocks)
    M = np.zeros((len(out_masks), ncols), dtype=np.int64)
    for sigma, sg, newmask, sgn in ptabs:
        pt = base_pt.permuted(sigma)
        col = 0
        for b in blocks:
            if b.nb == 0:
                continue
            V = b(pt)
            for r, m in enumerate(b.ev.comp_masks):
                tgt = row_of[int(newmask[m])]
                if int(sgn[m]) * sg == 1:
                    M[tgt, col:col + b.nb] += V[r]
                else:
                    M[tgt, col:col + b.nb] -= V[r]
            col += b.nb
    return M % P, out_masks


def sym_basis(n, pattern, ghost, D_fields, degree, rng, ptabs, start=8):
    """basis of the totally antisymmetric tensors whose components lie in the S_n-orbit of the given canonical
       eta-degree pattern, as a Block.  The number of evaluation points is doubled until the rank no longer changes
       (the rows at one point are not independent: a tensor linear in the numeric ghost gives fewer conditions than
       components).  Returns (Block or None, number of monomials)."""
    monos = pattern_monomials(n, pattern, ghost, D_fields)
    if not monos:
        return None, 0
    assert homogeneous(n, pattern, monos, D_fields, rng), "inhomogeneous monomial list"
    nc = len(monos) if len(monos) <= COMPRESS_ABOVE else COMPRESS_ABOVE
    while True:
        if nc == len(monos):
            blk = list(range(len(monos))); coef = [1] * len(monos)
        else:
            blk = [i % nc for i in range(len(monos))]
            rng.shuffle(blk)
            coef = [rng.randrange(1, P) for _ in monos]
        fam = Block(n, pattern, monos, blk, coef, nc)
        nsamp = start
        rows = []
        prev = None
        while True:
            while len(rows) < nsamp:
                pt = Point(n, rng)
                M, _ = sym_eval(n, pt, [fam], degree, ptabs)
                rows.append(M[np.nonzero(M.any(axis=1))[0]])
            E = np.vstack(rows)
            r, piv = rank_mod(E, P, return_pivots=True)
            if prev is not None and r == prev and (r < 0.8 * E.shape[0] or r == 0):
                break
            prev = r
            nsamp *= 2
        if nc == len(monos) or r <= 0.8 * nc:
            break
        nc = min(len(monos), 2 * nc)
    return (fam.restrict(piv) if r else None), len(monos)


def embed(n, M, masks):
    X = np.zeros((1 << (2 * n), M.shape[1]), dtype=np.int64)
    X[np.array(masks)] = M
    return X


def ward_complex(n, D0, r, rng, nB=8, verbose=True):
    """the three-term piece C^0(D0) -> C^1(D0+1) -> C^2(D0+2) of the rigid supersymmetry complex on totally
       antisymmetric n-point polynomial tensors, in R-charge sector r (eta-degree n + r at ghost number zero).
       Returns a dict of dimensions and ranks (over the prime field)."""
    ptabs = perm_tables(n)
    k0 = n + r
    t0 = time.time()
    res = {}
    B0 = []
    for pat in canonical_patterns(n, k0):
        b, nm = sym_basis(n, pat, None, D0, k0, rng, ptabs)
        if b is not None:
            B0.append(b)
        if verbose:
            print("    C^0 pattern %s: %d monomials, dimension %d   [%.0fs]" % (pat, nm, b.nb if b else 0, time.time() - t0), flush=True)
    B1 = {0: [], 1: []}
    for ghost, k1 in ((0, k0 + 1), (1, k0 - 1)):
        if k1 < 0 or k1 > 2 * n:
            continue
        for pat in canonical_patterns(n, k1):
            b, nm = sym_basis(n, pat, ghost, D0 + 1, k1, rng, ptabs)
            if b is not None:
                B1[ghost].append(b)
            if verbose:
                print("    C^1 (ghost eps_%d) pattern %s: %d monomials, dimension %d   [%.0fs]" % (ghost + 1, pat, nm, b.nb if b else 0, time.time() - t0), flush=True)
    d0 = sum(b.nb for b in B0)
    d1 = sum(b.nb for g in (0, 1) for b in B1[g])
    res.update(d0=d0, d1=d1)
    # evaluation of the bases and of Q on common points; the number of points is doubled until all ranks are stable
    Q = QOp(n)
    rows_QE0, rows_QE1, rows_E1, qq = [], [], [], []

    def rk(M):
        if M.shape[1] == 0:
            return 0
        nz = np.nonzero(M.any(axis=1))[0]
        return rank_mod(M[nz], P) if len(nz) else 0
    prev = None
    npts = nB
    while True:
        while len(rows_E1) < npts:
            pt = Point(n, rng)
            if B0:
                M0, m0 = sym_eval(n, pt, B0, k0, ptabs)
                X0 = embed(n, M0, m0)
            else:
                X0 = np.zeros((1 << (2 * n), 0), dtype=np.int64)
            parts = []
            for ghost, k1 in ((0, k0 + 1), (1, k0 - 1)):
                if not B1[ghost]:
                    continue
                M1, m1 = sym_eval(n, pt, B1[ghost], k1, ptabs)
                parts.append(embed(n, M1, m1))
            X1 = np.hstack(parts) if parts else np.zeros((1 << (2 * n), 0), dtype=np.int64)
            QX0 = Q.apply(pt, X0)
            QX1 = Q.apply(pt, X1)
            rows_QE0.append(QX0); rows_QE1.append(QX1); rows_E1.append(X1)
            qq.append(bool(Q.apply(pt, QX0).any()) or bool(Q.apply(pt, QX1).any()))
        QE0 = np.vstack(rows_QE0); QE1 = np.vstack(rows_QE1); E1 = np.vstack(rows_E1)
        cur = (rk(E1), rk(QE0), rk(QE1), rk(np.hstack([E1, QE0])))
        if verbose:
            print("    %d points: rank E1 = %d, rank Q|C0 = %d, rank Q|C1 = %d, rank [E1, Q C0] = %d   [%.0fs]" % ((npts,) + cur + (time.time() - t0,)), flush=True)
        if cur == prev:
            break
        prev = cur
        npts *= 2
    res["QQ_zero"] = not any(qq)
    res["points"] = npts
    res["rank_E0"] = d0
    res["rank_E1"], res["r0"], res["r1"], res["rank_E1_with_QE0"] = cur
    res["H0"] = d0 - res["r0"]
    res["H1"] = d1 - res["r1"] - res["r0"]
    res["time"] = time.time() - t0
    return res
