"""
wardn.py -- the rigid-supersymmetry Ward complex on totally antisymmetric n-point polynomial tensors (n = 4, 5):
antisymmetrized spaces by eta-degree pattern, bases, and ranks of Q over the prime field F_P.

Sizes at five points require three devices, each checked in the runs:
  * column compression: the monomials of a pattern are combined into random block sums (every monomial enters exactly
    one block with a random nonzero coefficient).  The number of blocks is kept at least 1.25 x the rank found.
  * row sketches: instead of storing all evaluation rows, a matrix M (rows x cols) is replaced by K = S M with S
    random over F_P and (cols + margin) rows; rank K = rank M and K has the same column relations as M unless a
    nonzero polynomial of degree <= rank in the entries of S vanishes (probability <= rank / P ~ 1e-6).
  * all ranks are required to be unchanged when the number of evaluation points is doubled.
Ranks use FLINT (python-flint) when available and the numpy elimination of lib5d otherwise.
"""
import os
import pickle
import time
from onshelln import *

try:
    import flint
    HAVE_FLINT = True
except ImportError:                                   # small cases still run
    HAVE_FLINT = False

CACHE = os.environ.get("WARD_CACHE") or os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "cache")

# ---------------------------------------------------------------------------------------------- linear algebra


def _fl(M):
    return flint.nmod_mat(int(M.shape[0]), int(M.shape[1]), M.ravel().tolist(), P)


def rank_p(M):
    M = np.asarray(M, dtype=np.int64)
    if M.size == 0:
        return 0
    M = M[np.nonzero(M.any(axis=1))[0]]
    if M.shape[0] == 0:
        return 0
    if HAVE_FLINT:
        return int(_fl(M).rank())
    return rank_mod(M, P)


def pivots_p(M):
    """(rank, pivot columns) of the row-reduced form"""
    M = np.asarray(M, dtype=np.int64)
    M = M[np.nonzero(M.any(axis=1))[0]]
    if M.size == 0:
        return 0, []
    if not HAVE_FLINT:
        return rank_mod(M, P, return_pivots=True)
    R, r = _fl(M).rref()
    piv, j = [], 0
    nc = M.shape[1]
    for i in range(int(r)):
        while int(R[i, j]) == 0:
            j += 1
        piv.append(j)
        j += 1
    return int(r), piv


def matmul_p(A, B):
    """A B mod P for int64 matrices with entries in [0, P), through exact float64 products of 16-bit limbs"""
    out = np.zeros((A.shape[0], B.shape[1]), dtype=np.int64)
    step = 256                                        # at most 256 terms of size < 2^32 per sum: exact in float64
    A1, A0 = (A >> 16).astype(np.float64), (A & 0xFFFF).astype(np.float64)
    B1, B0 = (B >> 16).astype(np.float64), (B & 0xFFFF).astype(np.float64)
    for s in range(0, A.shape[1], step):
        a1, a0, b1, b0 = A1[:, s:s + step], A0[:, s:s + step], B1[s:s + step], B0[s:s + step]
        hi = (a1 @ b1).astype(np.int64) % P
        mid = ((a1 @ b0).astype(np.int64) + (a0 @ b1).astype(np.int64)) % P
        lo = (a0 @ b0).astype(np.int64) % P
        t = (hi * 65536) % P
        t = ((t + mid) % P * 65536) % P
        out = (out + t + lo) % P
    return out


class RowSketch:
    """K = S M, accumulated block of rows by block of rows"""
    def __init__(self, ncols, seed, margin=60):
        self.m = ncols + margin
        self.K = np.zeros((self.m, ncols), dtype=np.int64)
        self.gen = np.random.default_rng(seed)
        self.rows = 0

    def add(self, B):
        B = np.asarray(B, dtype=np.int64)
        B = B[np.nonzero(B.any(axis=1))[0]]
        if B.shape[0] == 0 or B.shape[1] == 0:
            return
        self.rows += B.shape[0]
        S = self.gen.integers(0, P, size=(self.m, B.shape[0]), dtype=np.int64)
        self.K = (self.K + matmul_p(S, B)) % P

# ---------------------------------------------------------------------------------------------- patterns, symmetry


def canonical_patterns(n, ktot):
    return sorted(set(tuple(sorted(p)) for p in itertools.product(range(3), repeat=n) if sum(p) == ktot))


_PT = {}


def perm_tables(n):
    """for each permutation sigma of the legs: (sigma, sign of sigma, newmask, sign) with
       R_sigma: eta_{slot i, a} -> eta_{leg sigma(i), a}"""
    if n in _PT:
        return _PT[n]
    out = []
    ng = 2 * n
    for sigma in itertools.permutations(range(n)):
        newmask = np.zeros(1 << ng, dtype=np.int64)
        sgn = np.ones(1 << ng, dtype=np.int64)
        gmap = [2 * sigma[g // 2] + g % 2 for g in range(ng)]
        for m in range(1 << ng):
            img = [gmap[g] for g in range(ng) if m >> g & 1]
            newmask[m] = sum(1 << g for g in img)
            sgn[m] = perm_sign(img) if len(img) > 1 else 1
        out.append((sigma, perm_sign(sigma), newmask, sgn))
    _PT[n] = out
    return out


class Block:
    """a family of linear combinations of the monomials of one eta-degree pattern:
       element b = sum over monomials m with blk[m] == b of coef[m] * m"""
    def __init__(self, n, pattern, monos, blk, coef, nb):
        self.n, self.pattern, self.monos, self.nb = n, tuple(pattern), monos, nb
        self.blk, self.coef0 = list(blk), list(coef)
        order = np.argsort(np.array(blk), kind="stable")
        self.order = order
        self.coef = np.array(coef, dtype=np.int64)[order]
        sb = np.array(blk)[order]
        self.starts = np.searchsorted(sb, np.arange(nb))
        assert len(set(sb.tolist())) == nb, "empty block"
        self.plain = nb == len(monos) and all(c == 1 for c in coef)
        self.ev = Evaluator(n, monos, pattern)
        self.comp_masks = self.ev.comp_masks

    def __call__(self, pt):
        V = self.ev(pt)                                              # (comps, monos)
        W = (V[:, self.order] * self.coef[None, :]) % P
        if self.nb == len(self.monos):
            return W
        return np.add.reduceat(W, self.starts, axis=1) % P          # block sums; terms < P, few per block

    def restrict(self, keep):
        new_index = {b: i for i, b in enumerate(keep)}
        sel = [i for i, b in enumerate(self.blk) if b in new_index]
        return Block(self.n, self.pattern, [self.monos[i] for i in sel], [new_index[self.blk[i]] for i in sel],
                     [self.coef0[i] for i in sel], len(keep))

    def state(self):
        return dict(n=self.n, pattern=self.pattern, monos=self.monos, blk=self.blk, coef=self.coef0, nb=self.nb)

    @staticmethod
    def from_state(s):
        return Block(s["n"], s["pattern"], s["monos"], s["blk"], s["coef"], s["nb"])


def sym_eval(n, base_pt, blocks, degree):
    """antisymmetrized evaluation: columns = elements of the blocks (concatenated), rows = all masks of the given
       total eta-degree.  Sym(F)(X) = sum_sigma sgn(sigma) R_sigma[ F(sigma X) ]"""
    out_masks = masks_of_degree(n, degree)
    row_of = np.full(1 << (2 * n), -1, dtype=np.int64)
    row_of[np.array(out_masks)] = np.arange(len(out_masks))
    ncols = sum(b.nb for b in blocks)
    M = np.zeros((len(out_masks), ncols), dtype=np.int64)
    for sigma, sg, newmask, sgn in perm_tables(n):
        pt = base_pt.permuted(sigma)
        col = 0
        for b in blocks:
            V = b(pt)
            cm = np.array(b.comp_masks)
            tgt = row_of[newmask[cm]]
            s = sgn[cm] * sg
            M[tgt, col:col + b.nb] += V * s[:, None]
            col += b.nb
    return M % P, out_masks


def homogeneous(n, pattern, monos, D_fields, rng, t=3, sample=4000):
    """every monomial is homogeneous of degree D_fields in the lambda's: F(t lambda) = t^D F(lambda); on a random
       sample of the list if it is long"""
    if len(monos) > sample:
        monos = rng.sample(monos, sample)
    ps = momenta(n, rng)
    lams = [spinors(p) for p in ps]
    zs = [[rand_fr(rng), rand_fr(rng)] for _ in range(n)]
    eps = [[rand_fr(rng) for _ in range(4)] for _ in range(2)]
    p1 = Point(n, None, ps=ps, lams=lams, zs=zs, eps=eps)
    p2 = Point(n, None, ps=[[t * t * x for x in p] for p in ps],
               lams=[[[t * x for x in row] for row in lam] for lam in lams], zs=zs, eps=eps)
    ev = Evaluator(n, monos, pattern)
    V1, V2 = ev(p1), ev(p2)
    return bool(((V1 * pow(t, D_fields, P) - V2) % P == 0).all()) and bool(V1.any())


# ---------------------------------------------------------------------------------------------- orbit reduction


def _canon_ks(ks, free):
    return all(k in free for k in ks) and list(ks) == sorted(ks)


def relabel_name(n, name, h, mand):
    """the generator with all leg labels replaced by h, if that is again a generator of the list up to a sign;
       otherwise None.  (A chain read backwards is minus the chain; <u|w|u> depends on the order of w only by a sign;
       <theta_i| p_j p_k |u_i> is odd under j <-> k.)"""
    kind = name[0]
    if kind == "s":
        i, j = sorted((h[name[1]], h[name[2]]))
        nm = ("s", i, j)
        return nm if nm in mand else None
    if kind in ("e", "f"):
        return (kind, h[name[1]])
    if kind in ("a", "c"):
        i, j, ks = h[name[1]], h[name[2]], tuple(h[k] for k in name[3])
        if i > j:
            i, j, ks = j, i, ks[::-1]
        return (kind, i, j, ks) if _canon_ks(ks, free_between(n, i, j)) else None
    if kind == "b":
        i, j, ks = h[name[1]], h[name[2]], tuple(h[k] for k in name[3])
        return (kind, i, j, ks) if _canon_ks(ks, free_between(n, i, j)) else None
    if kind in ("g", "gp"):
        i, ks = h[name[1]], tuple(h[k] for k in name[2])
        if kind == "g" or len(ks) == 2:
            ks = tuple(sorted(ks))
        return (kind, i, ks) if _canon_ks(ks, free_of(n, i)) else None
    if kind in ("qu", "qt"):
        i, ks = h[name[2]], tuple(h[k] for k in name[3])
        return (kind, name[1], i, ks) if _canon_ks(ks, free_of(n, i)) else None
    raise ValueError(name)


def orbit_reduce(n, pattern, monos):
    """one representative for each class of monomials that are relabellings of each other by a permutation of legs
       with equal eta-degree.  For such a pair Sym(m') = +- Sym(m), so the span of the antisymmetrized monomials is
       unchanged.  Relabellings that leave the generator list are ignored (no reduction, no error).
       Returns (representatives, list of (index of representative, index of a dropped monomial) for checking)."""
    mand = set(mandelstams(n))
    index = {m: i for i, m in enumerate(monos)}
    parent = list(range(len(monos)))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    groups = {}
    for i, k in enumerate(pattern):
        groups.setdefault(k, []).append(i)
    stab = []
    for perms in itertools.product(*[itertools.permutations(g) for g in groups.values()]):
        h = list(range(n))
        for g, pm in zip(groups.values(), perms):
            for a, b in zip(g, pm):
                h[a] = b
        if h != list(range(n)):
            stab.append(h)
    cache = {}
    for i, mono in enumerate(monos):
        for hi, h in enumerate(stab):
            img = []
            for name, pw in mono:
                key = (hi, name)
                if key not in cache:
                    cache[key] = relabel_name(n, name, h, mand)
                nm = cache[key]
                if nm is None:
                    img = None
                    break
                img.append((nm, pw))
            if img is None:
                continue
            j = index.get(tuple(sorted(img)))
            if j is not None:
                a, b = find(i), find(j)
                if a != b:
                    parent[max(a, b)] = min(a, b)
    reps, pairs = [], []
    for i in range(len(monos)):
        r = find(i)
        if r == i:
            reps.append(monos[i])
        elif len(pairs) < 200000:
            pairs.append((r, i))
    return reps, pairs


def check_orbit_pairs(n, pattern, monos, pairs, degree, rng, sample=60):
    """numerical check of the claim behind orbit_reduce on a random sample of pairs: Sym(m') = +- Sym(m)"""
    if not pairs:
        return True
    pairs = rng.sample(pairs, min(sample, len(pairs)))
    ms = [monos[i] for pr in pairs for i in pr]
    fam = Block(n, pattern, ms, list(range(len(ms))), [1] * len(ms), len(ms))
    M, _ = sym_eval(n, Point(n, rng), [fam], degree)
    ok = True
    for q in range(len(pairs)):
        a, b = M[:, 2 * q], M[:, 2 * q + 1]
        ok &= bool(((a - b) % P == 0).all()) or bool(((a + b) % P == 0).all())
    return ok


def sym_basis(n, pattern, ghost, D_fields, degree, seed, nc0=2500, start=8, verbose=False, cache=True, reduce=True):
    """basis (as a Block) of the totally antisymmetric tensors whose components lie in the S_n-orbit of the given
       canonical eta-degree pattern.  Returns (Block or None, number of monomials, info)."""
    import onshelln
    key = "basis_n%d_D%d_g%s_%s_seed%d%s%s.pkl" % (n, D_fields, ghost, "".join(map(str, pattern)), seed,
                                                    "" if reduce else "_full", "_conv1" if onshelln.CONVENTION else "")
    path = os.path.join(CACHE, key)
    if cache and os.path.exists(path):
        with open(path, "rb") as f:
            st = pickle.load(f)
        return (Block.from_state(st["block"]) if st["block"] else None), st["nmonos"], st["info"]
    rng = random.Random(seed * 1000003 + hash((n, tuple(pattern), ghost, D_fields)) % 1000003)
    t0 = time.time()
    monos = pattern_monomials(n, pattern, ghost, D_fields)
    info = dict(monomials=len(monos))
    if not monos:
        return None, 0, info
    assert homogeneous(n, pattern, monos, D_fields, rng), "inhomogeneous monomial list"
    nall = len(monos)
    if reduce:
        reps, pairs = orbit_reduce(n, pattern, monos)
        assert check_orbit_pairs(n, pattern, monos, pairs, degree, rng), "orbit reduction: Sym(m') != +- Sym(m)"
        info["representatives"] = len(reps)
        if verbose:
            print("        %s ghost %s: %d monomials, %d representatives   [%.0fs]" % (pattern, ghost, nall, len(reps), time.time() - t0), flush=True)
        monos = reps
    nc = min(len(monos), nc0)
    block = None
    while True:
        if nc == len(monos):
            blk, coef = list(range(len(monos))), [1] * len(monos)
        else:
            blk = [i % nc for i in range(len(monos))]
            rng.shuffle(blk)
            coef = [rng.randrange(1, P) for _ in monos]
        fam = Block(n, pattern, monos, blk, coef, nc)
        sk = RowSketch(nc, seed=rng.randrange(1 << 30))
        npts, nsamp, prev = 0, start, None
        while True:
            while npts < nsamp:
                M, _ = sym_eval(n, Point(n, rng), [fam], degree)
                sk.add(M)
                npts += 1
            r, piv = pivots_p(sk.K)
            if verbose:
                print("        %s ghost %s: %d blocks, %d points, %d rows, rank %d   [%.0fs]"
                      % (pattern, ghost, nc, npts, sk.rows, r, time.time() - t0), flush=True)
            if prev is not None and r == prev and (r < 0.8 * sk.rows or r == 0):
                break
            prev = r
            nsamp *= 2
        if nc == len(monos) or r <= 0.8 * nc:
            break
        nc = min(len(monos), 2 * nc)
    block = fam.restrict(piv) if r else None
    info.update(blocks=nc, points=npts, rank=r, time=time.time() - t0)
    if cache:
        os.makedirs(CACHE, exist_ok=True)
        with open(path, "wb") as f:
            pickle.dump(dict(block=block.state() if block else None, nmonos=nall, info=info), f)
    return block, nall, info


def embed(n, M, masks):
    X = np.zeros((1 << (2 * n), M.shape[1]), dtype=np.int64)
    X[np.array(masks)] = M
    return X

# ---------------------------------------------------------------------------------------------- the complex


def ward_complex(n, D0, r, seed, nB=8, verbose=True, nc0=2500, max_points=None):
    """the piece C^0(D0) -> C^1(D0+1) -> C^2(D0+2) of the rigid supersymmetry complex on totally antisymmetric
       n-point polynomial tensors, in R-charge sector r (eta-degree n + r at ghost number zero)."""
    k0 = n + r
    t0 = time.time()
    res = dict(n=n, D0=D0, r=r, seed=seed, patterns={})
    B0, B1 = [], {0: [], 1: []}
    for pat in canonical_patterns(n, k0):
        b, nm, info = sym_basis(n, pat, None, D0, k0, seed, nc0=nc0, verbose=verbose)
        res["patterns"]["C0 %s" % (pat,)] = (nm, b.nb if b else 0)
        if b is not None:
            B0.append(b)
        if verbose:
            print("    C^0 pattern %s: %d monomials, dimension %d   [%.0fs]" % (pat, nm, b.nb if b else 0, time.time() - t0), flush=True)
    for ghost, k1 in ((0, k0 + 1), (1, k0 - 1)):
        if k1 < 0 or k1 > 2 * n:
            continue
        for pat in canonical_patterns(n, k1):
            b, nm, info = sym_basis(n, pat, ghost, D0 + 1, k1, seed, nc0=nc0, verbose=verbose)
            res["patterns"]["C1 eps_%d %s" % (ghost + 1, pat)] = (nm, b.nb if b else 0)
            if b is not None:
                B1[ghost].append(b)
            if verbose:
                print("    C^1 (ghost eps_%d) pattern %s: %d monomials, dimension %d   [%.0fs]" % (ghost + 1, pat, nm, b.nb if b else 0, time.time() - t0), flush=True)
    d0 = sum(b.nb for b in B0)
    d1 = sum(b.nb for g in (0, 1) for b in B1[g])
    res.update(d0=d0, d1=d1)
    rng = random.Random(seed * 7919 + 13)
    Q = QOp(n)
    skJ = RowSketch(d1 + d0, seed=seed + 101)          # [E1 | Q E0] on the rows of C^1
    skQ1 = RowSketch(d1, seed=seed + 202)              # Q E1 on the rows of C^2
    skE0 = RowSketch(d0, seed=seed + 303)              # E0, to confirm the dimension of C^0 on the common points
    qq, prev, npts, done = [], None, nB, 0
    while True:
        while done < npts:
            pt = Point(n, rng)
            if B0:
                M0, m0 = sym_eval(n, pt, B0, k0)
                X0 = embed(n, M0, m0)
            else:
                X0 = np.zeros((1 << (2 * n), 0), dtype=np.int64)
            parts = []
            for ghost, k1 in ((0, k0 + 1), (1, k0 - 1)):
                if B1[ghost]:
                    M1, m1 = sym_eval(n, pt, B1[ghost], k1)
                    parts.append(embed(n, M1, m1))
            X1 = np.hstack(parts) if parts else np.zeros((1 << (2 * n), 0), dtype=np.int64)
            QX0, QX1 = Q.apply(pt, X0), Q.apply(pt, X1)
            if done < 4:
                qq.append(bool(Q.apply(pt, QX0).any()) or bool(Q.apply(pt, QX1).any()))
            skJ.add(np.hstack([X1, QX0])); skQ1.add(QX1); skE0.add(X0)
            done += 1
        cur = (rank_p(skJ.K[:, :d1]), rank_p(skJ.K[:, d1:]), rank_p(skQ1.K), rank_p(skJ.K), rank_p(skE0.K))
        if verbose:
            print("    %d points: rank E1 = %d, rank Q|C0 = %d, rank Q|C1 = %d, rank [E1, Q C0] = %d, rank E0 = %d   [%.0fs]"
                  % ((npts,) + cur + (time.time() - t0,)), flush=True)
        if cur == prev or (max_points and npts >= max_points):
            break
        prev = cur
        npts *= 2
    res["stable"] = cur == prev
    res["QQ_zero"] = not any(qq)
    res["points"] = npts
    res["rank_E1"], res["r0"], res["r1"], res["rank_E1_with_QE0"], res["rank_E0"] = cur
    res["H0"] = d0 - res["r0"]
    res["H1"] = d1 - res["r1"] - res["r0"]
    res["ok"] = (res["stable"] and res["QQ_zero"] and res["rank_E1"] == d1 and res["rank_E0"] == d0
                 and res["rank_E1_with_QE0"] == res["rank_E1"])
    res["time"] = time.time() - t0
    return res
