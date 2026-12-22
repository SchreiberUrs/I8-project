"""
Cochain spaces of E(5,10) on Fourier modes (auditor's own code).

Block (nF, nV, m): legs 0..nF-1 forms, nF..n-1 vectors; h-degree m (potentials have degree 0, so a form
F = h ^ a carries one momentum).  Covector symbols: h_j -> j (0..n-1), a_j -> n+j (j < nF).

Spanning set (exhaustive): products of pairings <x_i, c> (one per vector leg) and determinants of
5 distinct covector symbols; multidegree in h fixed; made gauge invariant by antisymmetrising each a_j with one
designated occurrence of h_j (Koszul exactness); graded-symmetrised over S_nF x S_nV (sign of the vector
permutation).  By the first fundamental theorem for SL(5) and the Koszul argument these generators span the
space of gauge-invariant SL(5)-invariant multilinear functions of the given multidegree, restricted to the
constraint variety (sum h = 0, h_i.x_i = 0).  Products det(vectors)*det(covectors) are pairings, and
#covector slots - #vector slots = 5k > 0 in all blocks used, so no determinant of vectors is needed.
"""
import itertools, math, sys
import numpy as np
sys.path.insert(0, '/home/claude/audit')
import e5

# ------------------------------------------------------------------ enumeration
def compositions(m, n, lo=0):
    if n == 0:
        if m == 0:
            yield ()
        return
    for first in range(lo, m - lo * (n - 1) + 1):
        for rest in compositions(m - first, n - 1, lo):
            yield (first,) + rest

def sorted_within(d, nF):
    f = d[:nF]; v = d[nF:]
    return list(f) == sorted(f, reverse=True) and list(v) == sorted(v, reverse=True)

def partitions_into_dets(counts, k):
    """counts: dict symbol->multiplicity, total 5k. Yield sorted tuples of k sorted 5-tuples, distinct
    symbols within each det, as multisets (no ordering of dets)."""
    syms = sorted(s for s, c in counts.items() if c > 0)
    total = sum(counts.values())
    if total != 5 * k:
        return []
    if any(c > k for c in counts.values()):
        return []
    res = set()
    def rec(cnt, dets_left, prev):
        if dets_left == 0:
            if all(c == 0 for c in cnt.values()):
                yield ()
            return
        avail = [s for s in syms if cnt[s] > 0]
        # pigeonhole: symbol with count == dets_left must be in every remaining det
        must = [s for s in avail if cnt[s] == dets_left]
        if len(must) > 5:
            return
        others = [s for s in avail if cnt[s] < dets_left]
        for comb in itertools.combinations(others, 5 - len(must)):
            d = tuple(sorted(must + list(comb)))
            if prev is not None and d < prev:
                continue
            for c2 in comb + tuple(must):
                cnt[c2] -= 1
            for rest in rec(cnt, dets_left - 1, d):
                yield (d,) + rest
            for c2 in comb + tuple(must):
                cnt[c2] += 1
    for r in rec(dict(counts), k, None):
        res.add(r)
    return sorted(res)

def enumerate_monomials(nF, nV, m, positive=False, minpos=2, max_count=None):
    return list(iter_monomials(nF, nV, m, positive, minpos, max_count))

def iter_monomials(nF, nV, m, positive=False, minpos=2, max_count=None):
    """Return list of monomials (pairs, dets): pairs = tuple(covector symbol per vector leg),
    dets = tuple of sorted 5-tuples."""
    n = nF + nV
    nslots = nF + m - nV
    if nslots % 5 != 0 or nslots <= 0:
        return
    k = nslots // 5
    lo = minpos if positive else 0
    out = []
    cov_syms_a = [n + j for j in range(nF)]
    for d in compositions(m, n, lo):
        if not sorted_within(d, nF):
            continue
        # forms need at least one h_j to antisymmetrise with a_j
        if any(d[j] < 1 for j in range(nF)):
            continue
        vlegs = list(range(nF, n))
        choices = []
        for i in vlegs:
            ch = [j for j in range(n) if j != i and d[j] > 0] + cov_syms_a
            choices.append(ch)
        for pairs in itertools.product(*choices):
            used_a = [c for c in pairs if c >= n]
            if len(used_a) != len(set(used_a)):
                continue
            cnt = {}
            okk = True
            for j in range(n):
                cnt[j] = d[j] - sum(1 for c in pairs if c == j)
                if cnt[j] < 0:
                    okk = False; break
            if not okk:
                continue
            for j in range(nF):
                cnt[n + j] = 0 if (n + j) in used_a else 1
            for dets in partitions_into_dets(cnt, k):
                yield (tuple(pairs), dets)

def gauge_generators(mono, nF, nV):
    """For a monomial, list the gauge-invariant generators: each is a list of (sign, monomial) terms.
    For every form leg j choose one factor containing h_j (distinct factor choices)."""
    n = nF + nV
    pairs, dets = mono
    # factors: ('P', idx) for pairing of vector leg nF+idx, ('D', t) det index
    def factors_with(sym):
        fs = []
        for idx, c in enumerate(pairs):
            if c == sym:
                fs.append(('P', idx))
        for t, dd in enumerate(dets):
            if sym in dd:
                fs.append(('D', t))
        return fs
    per_form = []
    for j in range(nF):
        fa = factors_with(n + j)
        assert len(fa) == 1
        fh = factors_with(j)
        if not fh:
            return []
        # distinct choices: dets by index; pairings all distinct positions but equivalent under nothing
        per_form.append((fa[0], fh))
    gens = []
    for choice in itertools.product(*[fh for (_, fh) in per_form]):
        terms = [(1, (list(pairs), [list(dd) for dd in dets]))]
        for j, (fa, _) in enumerate(per_form):
            fh = choice[j]
            if fh == fa:   # same det: already gauge invariant (factor 2 dropped)
                continue
            new = []
            for s, (pp, dd) in terms:
                pp2 = list(pp); dd2 = [list(x) for x in dd]
                # swap a_j (in fa) with one h_j (in fh)
                def put(f, old, newsym, P_, D_):
                    if f[0] == 'P':
                        assert P_[f[1]] == old
                        P_[f[1]] = newsym
                    else:
                        lst = D_[f[1]]
                        pos = lst.index(old)
                        lst[pos] = newsym
                put(fa, n + j, j, pp2, dd2)
                put(fh, j, n + j, pp2, dd2)
                new.append((s, (pp, dd)))
                new.append((-s, (pp2, dd2)))
            terms = new
        gens.append([(s, (tuple(pp), tuple(tuple(x) for x in dd))) for s, (pp, dd) in terms])
    return gens

# ------------------------------------------------------------------ group data for symmetrisation
class Group:
    def __init__(self, nF, nV):
        self.nF, self.nV = nF, nV
        n = nF + nV; self.n = n
        nC = n + nF; self.nC = nC
        sig = []; eps = []
        for pf in itertools.permutations(range(nF)):
            for pv in itertools.permutations(range(nV)):
                perm = list(pf) + [nF + v for v in pv]   # leg l -> perm[l]
                sig.append(perm); eps.append(e5._perm_sign(pv))
        self.sig = np.array(sig, dtype=np.int64).reshape(len(sig), n)
        self.eps = np.array(eps, dtype=np.int64)
        G = len(sig)
        # covector symbol map
        cp = np.zeros((G, nC), dtype=np.int64)
        cp[:, :n] = self.sig
        cp[:, n:] = n + self.sig[:, :nF]
        self.cperm = cp
        self.subsets = list(itertools.combinations(range(nC), 5))
        self.subidx = {s: t for t, s in enumerate(self.subsets)}
        S = np.array(self.subsets, dtype=np.int64)          # (nS,5)
        img = cp[:, S]                                        # (G,nS,5)
        order = np.argsort(img, axis=2)
        srt = np.take_along_axis(img, order, axis=2)
        # sign of sorting permutation: count inversions
        inv = np.zeros(img.shape[:2], dtype=np.int64)
        for a in range(5):
            for b in range(a + 1, 5):
                inv += (img[:, :, a] > img[:, :, b])
        self.dsign = np.where(inv % 2 == 0, 1, -1).astype(np.int64)
        # index of sorted subset
        mult = np.array([nC ** (4 - r) for r in range(5)], dtype=np.int64)
        code = (srt * mult).sum(axis=2)
        lut = {int((np.array(s) * mult).sum()): t for t, s in enumerate(self.subsets)}
        self.dimg = np.vectorize(lambda c: lut[int(c)])(code).astype(np.int64)

_GROUPS = {}
def group(nF, nV):
    key = (nF, nV)
    if key not in _GROUPS:
        _GROUPS[key] = Group(nF, nV)
    return _GROUPS[key]

# ------------------------------------------------------------------ evaluation tables
def tables(pts, nF, nV):
    """pts canonical (forms first). Returns PT (n, nC, N) [rows for vector legs], DT (nS, N)."""
    P = e5.P
    n = nF + nV; nC = n + nF
    h = pts['h']; p = pts['p']; N = h.shape[0]
    cov = np.concatenate([h, p[:, :nF, :]], axis=1)          # (N, nC, 5)
    PT = np.zeros((n, nC, N), dtype=np.int64)
    for i in range(nF, n):
        PT[i] = (cov * p[:, i, None, :] % P).sum(axis=2).T % P
    g = group(nF, nV)
    S = np.array(g.subsets, dtype=np.int64)
    DT = np.zeros((len(S), N), dtype=np.int64)
    B = 400
    for s0 in range(0, len(S), B):
        rows = cov[:, S[s0:s0 + B], :]                        # (N, b, 5, 5)
        DT[s0:s0 + B] = e5.det5(rows).T
    return PT, DT

def sym_eval_monomial(mono, nF, nV, PT, DT):
    """Graded-symmetrised value of a monomial at all points: (N,)"""
    P = e5.P
    g = group(nF, nV)
    pairs, dets = mono
    N = DT.shape[1]
    G = g.sig.shape[0]
    val = np.ones((G, N), dtype=np.int64)
    for idx, c in enumerate(pairs):
        i = nF + idx
        val = val * PT[g.sig[:, i], g.cperm[:, c], :] % P
    for dd in dets:
        s = g.subidx[tuple(dd)] if tuple(dd) in g.subidx else None
        if s is None:   # unsorted or repeated symbol
            if len(set(dd)) < 5:
                return np.zeros(N, dtype=np.int64)
            srt = tuple(sorted(dd)); sg = e5._perm_sign([sorted(dd).index(x) for x in dd])
            s = g.subidx[srt]
        else:
            sg = 1
        col = DT[g.dimg[:, s], :] * (g.dsign[:, s] * sg)[:, None] % P
        val = val * col % P
    tot = ((val * g.eps[:, None]) % P).sum(axis=0) % P
    return tot

def eval_generator(gen, nF, nV, PT, DT):
    P = e5.P
    out = None
    for s, mono in gen:
        v = sym_eval_monomial(mono, nF, nV, PT, DT)
        v = v if s > 0 else (-v) % P
        out = v if out is None else (out + v) % P
    return out

# ------------------------------------------------------------------ rank helpers (python-flint)
import flint
def nmod_rank(M):
    """M: numpy int64 array (r, c) mod P."""
    if M.size == 0:
        return 0
    A = flint.nmod_mat(M.shape[0], M.shape[1], [int(v) for v in M.ravel()], e5.P)
    return A.rank()

def nmod_rref_pivots(M):
    """Row indices of a maximal independent set of rows of M (greedy, via transposed rref)."""
    A = flint.nmod_mat(M.shape[1], M.shape[0], [int(v) for v in M.T.ravel()], e5.P)
    R, rank = A.rref()
    piv = []
    r = 0
    for c in range(M.shape[0]):
        if r < rank and int(R[r, c]) != 0:
            piv.append(c); r += 1
    return piv

def nullspace(M):
    """Right nullspace of M (rows x cols) mod P: returns array (k, cols)."""
    A = flint.nmod_mat(M.shape[0], M.shape[1], [int(v) for v in M.ravel()], e5.P)
    X, nul = A.nullspace()
    cols = M.shape[1]
    K = np.array([[int(X[i, j]) for j in range(nul)] for i in range(cols)], dtype=np.int64)
    return K.T  # (nul, cols)

# ------------------------------------------------------------------ basis of a block
class Block:
    """Basis of the block (nF,nV,m) by streaming all gauge-invariant generators (exhaustive) through an
    incremental row-echelon basis of their values at N random points."""
    def __init__(self, nF, nV, m, positive=False, rng=None, verbose=True, n0=40, batch=3000,
                 sample=None, seed=1, gen_filter=None):
        self.nF, self.nV, self.m = nF, nV, m
        self.n = nF + nV
        self.positive = positive
        rng = rng or np.random.default_rng(12345)
        self.rng = rng
        N = n0
        while True:
            ok = self._run(N, rng, batch, sample, seed, verbose, gen_filter)
            if ok:
                break
            N *= 2
        if verbose:
            print(f'  block F{nF}V{nV} m={m} pos={positive}: monomials {self.n_monos}, generators {self.n_gens_all}'
                  f' -> dim = {self.dim} (evaluation points {self.npts})', flush=True)

    def _gens(self, sample, seed):
        nF, nV = self.nF, self.nV
        r = np.random.default_rng(seed)
        self.n_monos = 0; self.n_gens_all = 0
        for mo in iter_monomials(nF, nV, self.m, self.positive):
            self.n_monos += 1
            for g in gauge_generators(mo, nF, nV):
                self.n_gens_all += 1
                if sample is not None and r.random() > sample:
                    continue
                yield g

    def _run(self, N, rng, batch, sample, seed, verbose, gen_filter):
        P = e5.P
        nF, nV = self.nF, self.nV
        pts = e5.random_points(rng, e5.canon_types(nF, nV), N)
        PT, DT = tables(pts, nF, nV)
        basis_rows = np.zeros((0, N), dtype=np.int64); piv = []; basis = []
        buf = []
        def flush(buf, basis_rows, piv, basis):
            M = eval_many_tables(buf, nF, nV, PT, DT, N)
            for kk, c in enumerate(piv):
                M = (M - M[:, c:c+1] * basis_rows[kk][None, :]) % P
            nz = np.where(M.any(axis=1))[0]
            if len(nz) == 0:
                return basis_rows, piv, basis
            Rm = M[nz]
            newp = nmod_rref_pivots(Rm)
            for t in newp:
                row = Rm[t].copy()
                for kk, c in enumerate(piv):
                    row = (row - row[c] * basis_rows[kk]) % P
                c = int(np.nonzero(row)[0][0])
                row = row * e5.inv(row[c]) % P
                if len(piv):
                    basis_rows = (basis_rows - basis_rows[:, c:c+1] * row[None, :]) % P
                basis_rows = np.vstack([basis_rows, row[None, :]]); piv.append(c); basis.append(buf[nz[t]])
            return basis_rows, piv, basis
        for g in self._gens(sample, seed):
            buf.append(g)
            if len(buf) >= batch:
                basis_rows, piv, basis = flush(buf, basis_rows, piv, basis); buf = []
                if len(piv) > N - 15:
                    return False
        if buf:
            basis_rows, piv, basis = flush(buf, basis_rows, piv, basis)
        if len(piv) > N - 15:
            return False
        self.npts = N; self.dim = len(piv); self.basis = basis
        return True

    def evaluator(self):
        nF, nV = self.nF, self.nV
        basis = self.basis
        def f(q):
            if not basis:
                return np.zeros((0, q['h'].shape[0]), dtype=np.int64)
            return eval_many(basis, nF, nV, q)
        return f

def mono_key(mono):
    pairs, dets = mono
    sg = 1; nd = []
    for dd in dets:
        if len(set(dd)) < 5:
            return None, 0
        srt = tuple(sorted(dd))
        sg *= e5._perm_sign([srt.index(x) for x in dd])
        nd.append(srt)
    return (tuple(pairs), tuple(sorted(nd))), sg

def eval_many(gens, nF, nV, pts):
    """Evaluate a list of generators at a batch of points (canonical types): (len(gens), N)."""
    PT, DT = tables(pts, nF, nV)
    return eval_many_tables(gens, nF, nV, PT, DT, pts['h'].shape[0])

def eval_many_tables(gens, nF, nV, PT, DT, N):
    P = e5.P
    cache = {}
    M = np.zeros((len(gens), N), dtype=np.int64)
    for t, gen in enumerate(gens):
        acc = np.zeros(N, dtype=np.int64)
        for s, mono in gen:
            key, sg = mono_key(mono)
            if key is None:
                continue
            if key not in cache:
                cache[key] = sym_eval_monomial(key, nF, nV, PT, DT)
            v = cache[key]
            acc = (acc + (v if s * sg > 0 else P - v)) % P
        M[t] = acc
    return M

# ------------------------------------------------------------------ multi-cochain (K basis elements)
class MultiCochain:
    """Stacked basis of a graded space: list of Blocks; eval returns (K, N) with K = total dim."""
    def __init__(self, blocks):
        self.blocks = [b for b in blocks if b.dim > 0]
        self.K = sum(b.dim for b in self.blocks)
        self.offsets = {}
        o = 0
        for b in self.blocks:
            self.offsets[(b.nF, b.nV)] = (o, o + b.dim, b.evaluator())
            o += b.dim
    def eval(self, pts):
        types = pts['types']
        nF = types.count('F'); nV = types.count('V')
        N = pts['h'].shape[0]
        out = np.zeros((self.K, N), dtype=np.int64)
        if (nF, nV) not in self.offsets:
            return out
        a, b, f = self.offsets[(nF, nV)]
        order, sign = e5.koszul_sort(types, e5.CANON_KEY)
        q = {'types': e5.canon_types(nF, nV), 'h': pts['h'][:, order, :], 'p': pts['p'][:, order, :]}
        v = f(q) % e5.P
        out[a:b] = v if sign > 0 else (-v) % e5.P
        return out

def d_matrix(mc, n_target, form_counts, rng, npts_per, which='all'):
    """Matrix of delta on the MultiCochain mc: columns = basis elements, rows = evaluations at random
    (n_target)-leg points with the given form counts (shuffled leg order not needed)."""
    rows = []
    for a in form_counts:
        types = e5.canon_types(a, n_target - a)
        pts = e5.random_points(rng, types, npts_per)
        v = d_eval_multi(mc, pts, which)        # (K, N)
        rows.append(v.T)
    return np.concatenate(rows, axis=0) if rows else np.zeros((0, mc.K), dtype=np.int64)

def d_eval_multi(c, pts, which='all'):
    P = e5.P
    types = pts['types']
    n1 = len(types)
    N = pts['h'].shape[0]
    out = None
    deg = [e5.parity_s(t) for t in types]
    for i in range(n1):
        for j in range(i + 1, n1):
            ff = types[i] == 'F' and types[j] == 'F'
            if which == 'V' and ff:
                continue
            if which == 'F' and not ff:
                continue
            e = deg[i] * sum(deg[:i]) + deg[j] * (sum(deg[:j]) - deg[i])
            t, h, x = e5.shifted_bracket(types[i], pts['h'][:, i], pts['p'][:, i],
                                         types[j], pts['h'][:, j], pts['p'][:, j])
            rest = [k for k in range(n1) if k != i and k != j]
            nt = (t,) + tuple(types[k] for k in rest)
            nh = np.concatenate([h[:, None, :], pts['h'][:, rest, :]], axis=1)
            npol = np.concatenate([x[:, None, :], pts['p'][:, rest, :]], axis=1)
            v = c.eval({'types': nt, 'h': nh, 'p': npol})
            v = v if e % 2 == 0 else (-v) % P
            out = v if out is None else (out + v) % P
    return out

# ------------------------------------------------------------------ random sampling of generators (large blocks)
def random_monomial(nF, nV, m, positive, r, minpos=2, tries=200):
    n = nF + nV
    nslots = nF + m - nV
    if nslots % 5 or nslots <= 0:
        return None
    k = nslots // 5
    lo = minpos if positive else 0
    lo_f = max(lo, 1)
    for _ in range(tries):
        # random multidegree
        base = [lo_f if j < nF else lo for j in range(n)]
        rest = m - sum(base)
        if rest < 0:
            return None
        cuts = sorted(r.integers(0, rest + 1, size=n - 1).tolist())
        parts = [b - a for a, b in zip([0] + cuts, cuts + [rest])]
        d = [base[j] + parts[j] for j in range(n)]
        used = [0] * n
        a_used = set()
        pairs = []
        okk = True
        for i in range(nF, n):
            ch = [j for j in range(n) if j != i and used[j] < d[j]] + [n + j for j in range(nF) if (n + j) not in a_used]
            if not ch:
                okk = False; break
            c = ch[r.integers(0, len(ch))]
            pairs.append(c)
            if c >= n: a_used.add(c)
            else: used[c] += 1
        if not okk:
            continue
        pool = []
        for j in range(n):
            pool += [j] * (d[j] - used[j])
        pool += [n + j for j in range(nF) if (n + j) not in a_used]
        if len(pool) != 5 * k:
            continue
        # random partition into k dets with distinct entries
        for _t in range(20):
            perm = r.permutation(len(pool))
            dets = [tuple(sorted(pool[q] for q in perm[5 * t:5 * t + 5])) for t in range(k)]
            if all(len(set(dd)) == 5 for dd in dets):
                break
        else:
            continue
        mono = (tuple(pairs), tuple(sorted(dets)))
        gens = gauge_generators(mono, nF, nV)
        if not gens:
            continue
        return gens[r.integers(0, len(gens))]
    return None

class SampledBlock(Block):
    """Basis found by random sampling of generators until the rank is stable for `stall` consecutive
    generators (probabilistic completeness, as in agent B's method)."""
    def __init__(self, nF, nV, m, positive=False, rng=None, verbose=True, n0=40, batch=500, stall=None,
                 seed=1, max_gens=200000):
        self.nF, self.nV, self.m = nF, nV, m
        self.n = nF + nV; self.positive = positive
        rng = rng or np.random.default_rng(12345)
        self.rng = rng
        r = np.random.default_rng(seed)
        N = n0
        while True:
            ok = self._run_sampled(N, rng, r, batch, stall, max_gens)
            if ok:
                break
            N *= 2
        self.n_monos = None; self.n_gens_all = self.n_sampled
        if verbose:
            print(f'  sampled block F{nF}V{nV} m={m} pos={positive}: sampled {self.n_sampled} generators, '
                  f'last rank increase at {self.last_inc} -> dim = {self.dim} (points {self.npts})', flush=True)

    def _run_sampled(self, N, rng, r, batch, stall, max_gens):
        P = e5.P
        nF, nV = self.nF, self.nV
        pts = e5.random_points(rng, e5.canon_types(nF, nV), N)
        PT, DT = tables(pts, nF, nV)
        basis_rows = np.zeros((0, N), dtype=np.int64); piv = []; basis = []
        count = 0; last_inc = 0
        while True:
            buf = []; fails = 0
            while len(buf) < batch and fails < 50:
                g = random_monomial(nF, nV, self.m, self.positive, r, tries=2000)
                if g is None:
                    fails += 1
                    continue
                fails = 0
                buf.append(g)
            if not buf:
                break
            M = eval_many_tables(buf, nF, nV, PT, DT, N)
            for kk, c in enumerate(piv):
                M = (M - M[:, c:c+1] * basis_rows[kk][None, :]) % P
            nz = np.where(M.any(axis=1))[0]
            if len(nz):
                Rm = M[nz]
                newp = nmod_rref_pivots(Rm)
                for t in newp:
                    row = Rm[t].copy()
                    for kk, c in enumerate(piv):
                        row = (row - row[c] * basis_rows[kk]) % P
                    c = int(np.nonzero(row)[0][0])
                    row = row * e5.inv(row[c]) % P
                    if len(piv):
                        basis_rows = (basis_rows - basis_rows[:, c:c+1] * row[None, :]) % P
                    basis_rows = np.vstack([basis_rows, row[None, :]]); piv.append(c); basis.append(buf[nz[t]])
                    last_inc = count + int(nz[t]) + 1
            count += len(buf)
            if getattr(self, 'progress', True):
                print(f'    ... sampled {count}, rank {len(piv)}, last increase {last_inc}', flush=True)
            if len(piv) > N - 15:
                return False
            st = stall if stall is not None else max(2000, 3 * len(piv))
            if count - last_inc >= st or count >= max_gens:
                break
        self.npts = N; self.dim = len(piv); self.basis = basis; self.n_sampled = count; self.last_inc = last_inc
        return True
