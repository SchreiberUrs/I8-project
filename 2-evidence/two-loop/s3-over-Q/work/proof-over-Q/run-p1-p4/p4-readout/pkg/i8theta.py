#!/usr/bin/env python3
"""Two-loop theta terms of the twisted model on the released tests: resumable outer loop for S3 and for the Ward-identity control.

Strategy agent B, I8 project.  Version 1.1 (23 November 2026): any prime between 2^25 and 2^26 (file PRIME.txt, or the
environment variable I8_PRIME), and runs restricted to one orientation of the charged pair.  The arithmetic is that of
version 1.0; at the prime 67108859 with both orientations the unit sums are identical to those of version 1.0.
Needs python3 with numpy, and gcc.  See README.md, section "Version 1.1: a second prime".

    python3 i8theta.py plan [--count]                    numbers of work units [and of canonical placements, one minute]
    python3 i8theta.py selftest                          checks of the build (about 2 minutes)
    python3 i8theta.py run s3   OUT [--worker I --of N | --dynamic] [--max-units K] [--only SHAPE,ASSIGNMENT,CHUNK] [--orientations 1|2|12]
    python3 run_all.py [--benchmark]                     one computer, all threads, with progress and a forecast (see RUN-ON-NOTEBOOK.md)
    python3 i8theta.py run ward OUT [--worker I --of N] [--max-units K]
    python3 i8theta.py collect s3|ward OUT

Weight of a labelled graph T in a canonical presentation:  sigma(T) * (-1)^(n_B) * D(T) * I[N_T]   (no symmetry factor).
"""
import sys, os, time, itertools, ctypes, subprocess, json
from fractions import Fraction as Fr
from math import comb
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
VERSION = "1.1"
PRIME_OF_S3 = 67108859                             # the prime of version 1.0, at which S3 was run
def _prime():
    p = int(os.environ.get("I8_PRIME") or open(os.path.join(HERE, "PRIME.txt")).read().split()[0])
    # above 2^25: larger than every denominator that occurs (factorials and odd numbers far below 1000);
    # below 2^26: int64 products of two residues, and sums of up to 2^10 of them, do not overflow
    assert (1 << 25) < p < (1 << 26) and all(p % d for d in range(2, 8193)), "need a prime between 2^25 and 2^26 (PRIME.txt or I8_PRIME)"
    return p
P = _prime()
ORIENT = (1, 2)                                    # orientations of the charged pair that are computed (set by run)
inv = lambda a: pow(int(a) % P, P - 2, P)
fm = lambda q: (Fr(q).numerator % P) * inv(Fr(q).denominator) % P
SHAPES = ((1, 6, 6), (2, 5, 6), (3, 4, 6), (3, 5, 5), (4, 4, 5))
CHUNK = 480                                        # ordered placements per work unit (before the canonical filter)

# ------------------------------------------------------------------ released tests
FRAMES = np.load(os.path.join(HERE, "released_tests.npy")).astype(np.int64)        # (262, 8, 8): momentum (4), polarization (4) of the eight neutral forms
MOM = np.zeros((10, 5), dtype=np.int64); MOM[:8, :4] = FRAMES[0, :, :4]; MOM[8, 4] = 1; MOM[9, :4] = -FRAMES[0, :, :4].sum(axis=0); MOM[9, 4] = -1
assert all((FRAMES[r, :, :4] == FRAMES[0, :, :4]).all() for r in range(262)), "the 262 tests must share their momenta"

def s3_pols(orientation):
    """(1048, 10, 5): configurations in the order (row, q).  Orientation 1: vector e_q at leg 8, form potential e_q at leg 9.
       Orientation 2: form potential e_q at leg 8, vector (e_q, (-sum h)_q) at leg 9."""
    out = np.zeros((262, 4, 10, 5), dtype=np.int64); out[:, :, :8, :4] = FRAMES[:, None, :, 4:]
    for q in range(4):
        out[:, q, 8, q] = 1; out[:, q, 9, q] = 1
        if orientation == 2: out[:, q, 9, 4] = MOM[9, q]
    return out.reshape(-1, 10, 5) % P

EPS = np.zeros((5,) * 5, dtype=np.int64)
for perm in itertools.permutations(range(5)):
    EPS[perm] = (-1) ** sum(perm[i] > perm[j] for i in range(5) for j in range(i + 1, 5))

def ward_configs(n=4, seed=11):
    """n sets of ten form potentials and a constant two-form b; returns pol (n, 10, 5) and vec (n, 10, 5) with vec[c, i] = [b, F_i]"""
    rng = np.random.default_rng(seed); pol = np.zeros((n, 10, 5), dtype=np.int64); vec = np.zeros((n, 10, 5), dtype=np.int64)
    for c in range(n):
        pol[c, :8, :4] = FRAMES[int(rng.integers(262)), :, 4:]; pol[c, 8:, :] = rng.integers(-2, 3, size=(2, 5))
        b = rng.integers(-2, 3, size=(5, 5)); b = b - b.T
        vec[c] = np.einsum("mjkln,jk,xl,xn->xm", EPS, b, MOM, pol[c]); assert not (vec[c] * MOM).sum(axis=1).any()
    return pol, vec

# ------------------------------------------------------------------ patterns, signs, Jacobian
IN_END = {"B": "mu", "J": "gamma", "Sp": "mu", "Sm": "gamma"}; OUT_END = {"B": "mu", "J": "gamma", "Sp": "gamma", "Sm": "mu"}; OPP = {"mu": "gamma", "gamma": "mu"}
def hub_ends(hub): return ["gamma"] * 3 if hub[0] == "J" else ["gamma" if a == hub[1] else "mu" for a in range(3)]

def valid_patterns(shape):
    m = [L - 1 for L in shape]; out = []; hubs = [("J", None)] + [("BF", g) for g in range(3)]
    for H1 in hubs:
        for H2 in hubs:
            e1, e2 = hub_ends(H1), hub_ends(H2); per_path = []
            for a in range(3):
                seqs = []
                for seq in itertools.product(("B", "J", "Sp", "Sm"), repeat=m[a]):
                    ends = [e1[a]] + [t for k in seq for t in (IN_END[k], OUT_END[k])] + [e2[a]]
                    if all(ends[2 * i] == OPP[ends[2 * i + 1]] for i in range(m[a] + 1)): seqs.append(seq)
                per_path.append(seqs)
            for combo in itertools.product(*per_path):
                kinds = [k for seq in combo for k in seq]
                if sum(k in ("Sp", "Sm") for k in kinds) == 1 and sum(k in ("B", "Sp", "Sm") for k in kinds) + (H1[0] == "BF") + (H2[0] == "BF") == 7: out.append((H1, H2, combo))
    return out

def sigma(shape, H1, H2, kinds):
    """Wick sign: sorts (mu-edge pairs of the vertices with two internal mu, each pair increasing; then the mu-edge at the external mu) into edge order"""
    m = [L - 1 for L in shape]; pairs = []; single = None; e1, e2 = hub_ends(H1), hub_ends(H2)
    if H1[0] == "BF": pairs.append(sorted((a, 0) for a in range(3) if e1[a] == "mu"))
    if H2[0] == "BF": pairs.append(sorted((a, m[a]) for a in range(3) if e2[a] == "mu"))
    for a in range(3):
        for i, k in enumerate(kinds[a]):
            if k == "B": pairs.append([(a, i), (a, i + 1)])
            elif k == "Sp": single = (a, i)
            elif k == "Sm": single = (a, i + 1)
    seq = [e for p in sorted(pairs) for e in p] + [single]; assert len(set(seq)) == 13
    return (-1) ** sum(seq[i] > seq[j] for i in range(13) for j in range(i + 1, 13))

_PAT = {}
def patterns(shape):
    """dict: position (a, i) of the vertex with the external mu -> list of (H1, H2, kinds, sigma)"""
    if shape not in _PAT:
        d = {}
        for H1, H2, kinds in valid_patterns(shape):
            (a, i), = [(a, i) for a in range(3) for i, k in enumerate(kinds[a]) if k in ("Sp", "Sm")]
            d.setdefault((a, i), []).append((H1, H2, kinds, sigma(shape, H1, H2, kinds)))
        _PAT[shape] = d
    return _PAT[shape]

V = [(-2, 1), (1, -2), (1, 1)]
def jacobian(place, mom=None):
    mom = MOM if mom is None else mom
    M = [[v * int(c) % P for v in V[a] for c in mom[leg]] for a in range(3) for leg in place[a]]; n = 10; d = 1
    for c in range(n):
        piv = next((i for i in range(c, n) if M[i][c]), None)
        if piv is None: return 0
        if piv != c: M[c], M[piv] = M[piv], M[c]; d = -d
        d = d * M[c][c] % P; iv = inv(M[c][c])
        for i in range(c + 1, n):
            if M[i][c]:
                f = M[i][c] * iv % P; M[i] = [(x - f * y) % P for x, y in zip(M[i], M[c])]
    return d % P

def orbit(shape, place):
    """the placements that present the same labelled graphs: all paths reversed; two paths of equal length exchanged"""
    rev = tuple(tuple(reversed(p)) for p in place); out = [tuple(place), rev]
    for a in range(3):
        for b in range(a + 1, 3):
            if shape[a] == shape[b]:
                sw = lambda pl: tuple(pl[b] if c == a else pl[a] if c == b else pl[c] for c in range(3))
                out += [sw(place), sw(rev)]
    return out
flat = lambda place: tuple(l for p in place for l in p)
def canonical(shape, place): return flat(place) == min(flat(o) for o in orbit(shape, place))

_ASG = {}
def assignments(shape):
    """leg assignments (three sets, in increasing order inside each path) with nonzero Jacobian"""
    if shape not in _ASG:
        m = [L - 1 for L in shape]; out = []
        for A in itertools.combinations(range(10), m[0]):
            rest = [l for l in range(10) if l not in A]
            for B in itertools.combinations(rest, m[1]):
                C = tuple(l for l in rest if l not in B)
                if jacobian((A, B, C)): out.append((A, B, C))
        _ASG[shape] = out
    return _ASG[shape]

def units():
    """work units (shape index, assignment index, chunk index)"""
    out = []
    for si, shape in enumerate(SHAPES):
        m = [L - 1 for L in shape]; norders = int(np.prod([np.prod(range(1, t + 1)) for t in m]))
        for ai in range(len(assignments(shape))): out += [(si, ai, c) for c in range((norders + CHUNK - 1) // CHUNK)]
    return out

def placements(si, ai, chunk):
    shape = SHAPES[si]; A, B, C = assignments(shape)[ai]
    it = itertools.product(itertools.permutations(A), itertools.permutations(B), itertools.permutations(C))
    return [pl for pl in itertools.islice(it, chunk * CHUNK, (chunk + 1) * CHUNK) if canonical(shape, pl)]

# ------------------------------------------------------------------ moments (as in stages/s2_fast_table.py)
DEG = 8; B9 = 9
KAPPAS = sorted((k for k in itertools.product(range(B9), repeat=5) if sum(k) <= DEG), key=lambda k: (sum(k), k))
KCODE = {k: sum(k[l] * B9 ** l for l in range(5)) for k in KAPPAS}
BYDEG = [[k for k in KAPPAS if sum(k) == n] for n in range(B9)]
CODES = [np.array([KCODE[k] for k in BYDEG[n]], dtype=np.int64) for n in range(B9)]
LOWER = [[np.array([KCODE[tuple(k[j] - (j == l) for j in range(5))] if k[l] else -1 for k in BYDEG[n]], dtype=np.int64) for l in range(5)] for n in range(B9)]
FACT = [1] * 40
for i in range(1, 40): FACT[i] = FACT[i - 1] * i % P
IFACT = [inv(f) for f in FACT]
def _kf(k):
    r = 1
    for t in k: r = r * FACT[t] % P
    return r
KFACT = [np.array([_kf(k) for k in BYDEG[n]], dtype=np.int64) for n in range(B9)]

def path_moments(legs):
    """mu[code of kappa] = integral over the ordered simplex of qbar^kappa, for one ordered path"""
    m = len(legs); G = np.zeros(B9 ** 5 + 1, dtype=np.int64); G[0] = 1; q = np.zeros(5, dtype=np.int64)
    for leg in legs:
        q = q + MOM[leg]; qq = [int(t) % P for t in q]
        for n in range(1, B9):
            acc = G[CODES[n]].copy()
            for l in range(5):
                if qq[l]: acc = (acc + qq[l] * G[LOWER[n][l]]) % P
            G[CODES[n]] = acc
    mu = np.zeros(B9 ** 5, dtype=np.int64)
    for n in range(B9): mu[CODES[n]] = G[CODES[n]] * KFACT[n] % P * IFACT[m + n] % P
    return mu

def poch(x, k):
    r = Fr(1)
    for i in range(k): r *= (x + i)
    return r
_X = {}
def x_table(shape):
    """X[n, d] = (1/4) E_x[prod_a x_a^(5 - m_a + n_a) (x_a - 1)^(d_a)], x ~ Dirichlet(1/2, 1/2, 1/2); code = sum n_a 9^a + sum d_a 9^(3+a)"""
    if shape not in _X:
        e = [6 - L for L in shape]; D = {}
        def dm(t):
            if t not in D: D[t] = fm(poch(Fr(1, 2), t[0]) * poch(Fr(1, 2), t[1]) * poch(Fr(1, 2), t[2]) / poch(Fr(3, 2), sum(t)))
            return D[t]
        X = np.zeros(B9 ** 6, dtype=np.int64)
        for nd in itertools.product(range(B9), repeat=6):
            if sum(nd) > DEG: continue
            n, d = nd[:3], nd[3:]; tot = 0
            for j in itertools.product(*[range(t + 1) for t in d]):
                c = 1
                for a in range(3): c *= comb(d[a], j[a]) * (-1) ** (d[a] - j[a])
                tot += c * dm(tuple(e[a] + n[a] + j[a] for a in range(3)))
            X[sum(nd[i] * B9 ** i for i in range(6))] = tot % P * inv(4) % P
        _X[shape] = X
    return _X[shape]

# ------------------------------------------------------------------ compiled kernel
def build(big=False):
    so = os.path.join(HERE, "theta_kernel_%d%s.so" % (P, "_big" if big else "")); src = os.path.join(HERE, "theta_kernel.c")     # one kernel per prime
    if not os.path.exists(so) or os.path.getmtime(so) < os.path.getmtime(src):
        subprocess.check_call(["gcc", "-O2", "-shared", "-fPIC", "-DPRIME=%dLL" % P] + (["-DHB=20", "-DGB=22", "-DARENA_BITS=24"] if big else []) + ["-o", so, src])
    return so
I32 = np.ctypeslib.ndpointer(dtype=np.int32, flags="C_CONTIGUOUS"); I64 = np.ctypeslib.ndpointer(dtype=np.int64, flags="C_CONTIGUOUS"); U64 = np.ctypeslib.ndpointer(dtype=np.uint64, flags="C_CONTIGUOUS")
def load_kernel(big=False):
    """the compiled kernel; big: larger hash tables, for numerators at generic momenta (used by the self-test only)"""
    k = ctypes.CDLL(build(big))
    k.prime_of_build.restype = ctypes.c_int64; assert k.prime_of_build() == P, "the kernel was built for another prime: delete theta_kernel_*.so"
    k.numerators.restype = ctypes.c_int64; k.numerators.argtypes = [I32, I32, I32, I32, I64, I64, ctypes.c_int64, I32, I64, I64, ctypes.c_int64]
    k.union_size.restype = ctypes.c_int64; k.union_keys.argtypes = [U64]
    k.transport.argtypes = [U64, ctypes.c_int64, I64, I64, I64, I64, I64]; k.contract.argtypes = [I32, I64, I64, ctypes.c_int64, I64, I64]
    return k
lib = load_kernel()
KIND = {"B": 0, "J": 1, "Sp": 2, "Sm": 3}
CAP = 1 << 24; OI = np.zeros(CAP, dtype=np.int32); OC = np.zeros(CAP, dtype=np.int64); MOMP = np.ascontiguousarray(MOM % P)

class Overflow(Exception): pass
def values(shape, place, jobs, mucache):
    """jobs: list of (H1, H2, kinds, pols).  Returns one array of values I[N] per job (one value per configuration)."""
    m = np.array([L - 1 for L in shape], dtype=np.int32); ll = np.array(flat(place), dtype=np.int32); pos = 0; cl = []; lib.union_reset()
    for H1, H2, kinds, pols in jobs:
        hubs = np.array([int(H1[0] == "J"), H1[1] or 0, int(H2[0] == "J"), H2[1] or 0], dtype=np.int32)
        kk = np.array([KIND[k] for a in range(3) for k in kinds[a]], dtype=np.int32); counts = np.zeros(len(pols), dtype=np.int64)
        n = lib.numerators(m, hubs, kk, ll, MOMP, pols, len(pols), OI[pos:], OC[pos:], counts, CAP - pos)
        if n == -2: raise Overflow()
        if n < 0: raise RuntimeError("kernel: hash table or arena too small (code %d)" % n)
        pos += int(n); cl.append(counts)
    keys = np.zeros(int(lib.union_size()), dtype=np.uint64)
    if len(keys): lib.union_keys(keys)
    mu = []
    for a in range(3):
        if place[a] not in mucache: mucache[place[a]] = path_moments(place[a])
        mu.append(mucache[place[a]])
    J = np.zeros(len(keys), dtype=np.int64); lib.transport(keys, len(keys), x_table(shape), mu[0], mu[1], mu[2], J)
    cnt = np.concatenate(cl); vals = np.zeros(len(cnt), dtype=np.int64); lib.contract(OI, OC, cnt, len(cnt), J, vals)
    return np.split(vals, np.cumsum([len(c) for c in cl])[:-1])

def values_safe(shape, place, jobs, mucache):
    try: return values(shape, place, jobs, mucache)
    except Overflow: return [values(shape, place, [j], mucache)[0] for j in jobs]         # one pattern at a time

# ------------------------------------------------------------------ the two computations for one placement
_POLS = {}
def s3_placement(shape, place, mucache):
    """(2, 262): for each orientation, sum over patterns and q of sigma * chart * D * I, on every row"""
    if not _POLS: _POLS.update({1: np.ascontiguousarray(s3_pols(1)), 2: np.ascontiguousarray(s3_pols(2))})
    w0 = (-1) ** (shape[1] - 1) * jacobian(place) % P; out = np.zeros((2, 262), dtype=np.int64); where = {l: (a, i) for a in range(3) for i, l in enumerate(place[a])}; nnum = 0
    for o, vlabel in ((1, 8), (2, 9)):
        if o not in ORIENT: continue                # the row of the other orientation stays zero
        pats = patterns(shape).get(where[vlabel], [])
        if not pats: continue
        res = values_safe(shape, place, [(H1, H2, kinds, _POLS[o]) for H1, H2, kinds, sg in pats], mucache)
        for (H1, H2, kinds, sg), v in zip(pats, res):
            out[o - 1] = (out[o - 1] + sg * w0 % P * (v.reshape(262, 4).sum(axis=1) % P)) % P; nnum += len(v)
    return out, nnum

def ward_placement(shape, place, mucache, cfg):
    """(10, n): entry [i, c] = sum over the patterns with the external mu at leg i of sigma * chart * D * I, with leg i replaced by [b, F_i]"""
    pol, vec = cfg; n = len(pol); w0 = (-1) ** (shape[1] - 1) * jacobian(place) % P; out = np.zeros((10, n), dtype=np.int64); jobs = []; meta = []
    for (a, i), pats in patterns(shape).items():
        leg = place[a][i]; p1 = pol.copy(); p1[:, leg] = vec[:, leg]; p1 = np.ascontiguousarray(p1 % P)
        for H1, H2, kinds, sg in pats: jobs.append((H1, H2, kinds, p1)); meta.append((leg, sg))
    for (leg, sg), v in zip(meta, values_safe(shape, place, jobs, mucache)): out[leg] = (out[leg] + sg * w0 % P * v) % P
    return out, len(jobs) * n

# ------------------------------------------------------------------ outer loop
def run_info(mode, outdir, orient=None):
    """every output directory belongs to one prime, one set of orientations and one version: RUN-INFO.json"""
    f = os.path.join(outdir, "RUN-INFO.json"); want = {"mode": mode, "prime": P, "package_version": VERSION}
    if not os.path.exists(f):
        assert orient is not None, "%s has no RUN-INFO.json: not an output directory of version %s" % (outdir, VERSION)
        tmp = "%s.%d.tmp" % (f, os.getpid()); json.dump(dict(want, orientations=list(orient)), open(tmp, "w"))
        try: os.link(tmp, f)                        # atomic: the first worker wins
        except FileExistsError: pass
        os.remove(tmp)
    info = json.load(open(f))
    assert all(info[k] == v for k, v in want.items()), "%s was started with %s; this call has %s" % (outdir, info, want)
    assert orient is None or info["orientations"] == list(orient), "%s was started with the orientations %s" % (outdir, info["orientations"])
    return info

def run(mode, outdir, worker=0, of=1, max_units=None, only=None, dynamic=False, orient=(1, 2)):
    """static: the units with index = worker modulo of.  dynamic: any unit that has no result and no lock (for cores of unequal speed)."""
    global ORIENT
    assert tuple(orient) in ((1, 2), (1,), (2,)) and (mode == "s3" or tuple(orient) == (1, 2))
    os.makedirs(outdir, exist_ok=True); run_info(mode, outdir, orient); ORIENT = tuple(orient); done = 0; cfg = ward_configs() if mode == "ward" else None; mucache = {}; last = None; npl = 0; tprog = 0.0
    todo = [only] if only is not None else units() if dynamic else [u for k, u in enumerate(units()) if k % of == worker]
    prog = os.path.join(outdir, "progress_%d.txt" % os.getpid())
    def progress(force=False):
        nonlocal tprog
        if not dynamic or (not force and time.time() - tprog < 5): return
        tprog = time.time()
        try:
            import resource; rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        except Exception: rss = 0
        with open(prog + ".tmp", "w") as f: f.write("%d %d %.1f\n" % (npl, rss, tprog))
        os.replace(prog + ".tmp", prog)
    for si, ai, c in todo:
        name = os.path.join(outdir, "%s_%d_%04d_%03d.npz" % (mode, si, ai, c)); lock = name + ".lock"
        if os.path.exists(name): continue
        if max_units is not None and done >= max_units: break
        if dynamic:
            try: os.close(os.open(lock, os.O_CREAT | os.O_EXCL | os.O_WRONLY))
            except FileExistsError: continue
        if last != (si, ai): mucache.clear(); last = (si, ai)
        shape = SHAPES[si]; t0 = time.time(); tot = None; nnum = 0; pls = placements(si, ai, c)
        for pl in pls:
            r, k = s3_placement(shape, pl, mucache) if mode == "s3" else ward_placement(shape, pl, mucache, cfg)
            tot = r if tot is None else (tot + r) % P; nnum += k; npl += 1; progress()
        if tot is None: tot = np.zeros((2, 262) if mode == "s3" else (10, len(cfg[0])), dtype=np.int64)
        tmp = name + ".tmp.npz"; np.savez(tmp, sums=tot, placements=len(pls), numerators=nnum, seconds=time.time() - t0, prime=P, orientations=np.array(ORIENT)); os.replace(tmp, name); done += 1
        if dynamic and os.path.exists(lock): os.remove(lock)
        progress(True)
        print("%s unit shape %s assignment %d chunk %d: %d canonical placements, %d numerators, %.1f s" % (mode, shape, ai, c, len(pls), nnum, time.time() - t0), flush=True)
    return done

def collect(mode, outdir):
    info = run_info(mode, outdir); us = units(); per = {}; missing = 0; secs = 0.0; npl = 0
    for si, ai, c in us:
        name = os.path.join(outdir, "%s_%d_%04d_%03d.npz" % (mode, si, ai, c))
        if not os.path.exists(name): missing += 1; continue
        z = np.load(name); assert int(z["prime"]) == P and z["orientations"].tolist() == info["orientations"], name; per[si] = (per.get(si, 0) + z["sums"]) % P; secs += float(z["seconds"]); npl += int(z["placements"])
    print("%s: %d of %d units present; %d canonical placements; %.1f CPU-hours" % (mode, len(us) - missing, len(us), npl, secs / 3600))
    if missing: print("INCOMPLETE: the sums below are partial"); 
    res = {"prime": P, "mode": mode, "package_version": VERSION, "orientations": info["orientations"], "complete": missing == 0, "per_shape": {"%d%d%d" % SHAPES[si]: per[si].tolist() for si in sorted(per)}}
    if mode == "ward" and per:
        total = sum(per.values()) % P; ident = total.sum(axis=0) % P
        res["identity_per_configuration"] = ident.tolist(); print("Ward identity, sum over the ten legs and all shapes, one number per configuration (0 = holds):", ident.tolist())
        for si in sorted(per): print("   shape %s alone: %s" % (SHAPES[si], (per[si].sum(axis=0) % P).tolist()))
    json.dump(res, open(os.path.join(outdir, "%s_result.json" % mode), "w")); return res

if __name__ == "__main__":
    a = sys.argv[1:]; opt = lambda k, d: int(a[a.index(k) + 1]) if k in a else d
    if a[:1] == ["plan"]:
        us = units(); print("package version %s, prime %d" % (VERSION, P)); print("leg assignments with nonzero Jacobian by shape:", [len(assignments(s)) for s in SHAPES]); print("work units:", len(us), "of at most", CHUNK, "ordered placements each")
        if "--count" in a:                                     # about one minute: the canonical placements, counted by enumeration
            cnt = [0] * 5
            for si, ai, c in us: cnt[si] += len(placements(si, ai, c))
            print("canonical placements by shape:", cnt, "total", sum(cnt), "(expected 115200, 230400, 230400, 184320, 207360; total 967680)")
    elif a[:1] == ["run"]: run(a[1], a[2], opt("--worker", 0), opt("--of", 1), opt("--max-units", None), tuple(int(t) for t in a[a.index("--only") + 1].split(",")) if "--only" in a else None, "--dynamic" in a,
                               tuple(int(t) for t in a[a.index("--orientations") + 1]) if "--orientations" in a else (1, 2))
    elif a[:1] == ["collect"]: collect(a[1], a[2])
    elif a[:1] == ["selftest"]:
        import selftest; selftest.main()
    else: print(__doc__)
