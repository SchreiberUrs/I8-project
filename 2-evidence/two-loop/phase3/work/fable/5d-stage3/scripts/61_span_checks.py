"""
61_span_checks.py -- two controls on the enumerated spaces, pattern by pattern.

    python3 61_span_checks.py n D0 [r] [--full | --only-full]

(a) Convention independence.  The generator list removes one momentum by momentum conservation.  Removing the
    largest remaining label (convention 0) or the smallest (convention 1) gives two different lists of monomials.
    If the reductions behind the list are right, both span the same space of antisymmetric tensors:
        rank A = rank B = rank [A | B].
(b) Orbit reduction.  With --full, the basis obtained from one representative per relabelling class is compared with
    the basis obtained from all monomials, for the patterns of C^1 with ghost eps_1:  rank = rank [reduced | full].
    At degree 8 this includes the chains with three interior momenta, which do not occur at degree 7.
    --only-full skips (a).
"""
import sys
import onshelln
from wardn import *

n, D0 = int(sys.argv[1]), int(sys.argv[2])
args = [a for a in sys.argv[3:] if not a.startswith("--")]
r = int(args[0]) if args else 0
only_full = "--only-full" in sys.argv
full = "--full" in sys.argv or only_full
seed = 5
k0 = n + r
jobs = [(None, D0, k0, pat) for pat in canonical_patterns(n, k0)]
for ghost, k1 in ((0, k0 + 1), (1, k0 - 1)):
    jobs += [(ghost, D0 + 1, k1, pat) for pat in canonical_patterns(n, k1)]


def joint_rank(blocks, degree, rng):
    ncols = sum(b.nb for b in blocks)
    sk = RowSketch(ncols, seed=rng.randrange(1 << 30))
    npts, prev = 8, None
    done = 0
    while True:
        while done < npts:
            M, _ = sym_eval(n, Point(n, rng), blocks, degree)
            sk.add(M)
            done += 1
        cur = [rank_p(sk.K)]
        col = 0
        for b in blocks:
            cur.append(rank_p(sk.K[:, col:col + b.nb]))
            col += b.nb
        if cur == prev:
            return cur
        prev = cur
        npts *= 2


ok = True
rng = random.Random(99)
print("n = %d, D0 = %d, R-charge %d" % (n, D0, r))
if not only_full:
    print("(a) convention independence")
for ghost, D, k, pat in ([] if only_full else jobs):
    onshelln.CONVENTION = 0
    A, nmA, _ = sym_basis(n, pat, ghost, D, k, seed, nc0=5000)
    onshelln.CONVENTION = 1
    B, nmB, _ = sym_basis(n, pat, ghost, D, k, seed, nc0=5000)
    onshelln.CONVENTION = 0
    if A is None or B is None:
        good = A is None and B is None
        print("  ghost %-4s %s: empty in both conventions: %s" % (ghost, pat, good))
        ok &= good
        continue
    rj, ra, rb = joint_rank([A, B], k, rng)
    good = rj == ra == rb == A.nb == B.nb
    ok &= good
    print("  ghost %-4s %s: monomials %d / %d, rank A = %d, rank B = %d, rank [A | B] = %d   %s"
          % (ghost, pat, nmA, nmB, ra, rb, rj, "same space" if good else "DIFFERENT"), flush=True)
if full:
    print("(b) orbit reduction against the full monomial list (ghost eps_1 patterns)")
    for ghost, D, k, pat in jobs:
        if ghost != 0:
            continue
        A, nm, _ = sym_basis(n, pat, ghost, D, k, seed, nc0=5000)
        F, _, _ = sym_basis(n, pat, ghost, D, k, seed, nc0=5000, reduce=False)
        if A is None or F is None:
            ok &= A is None and F is None
            continue
        rj, ra, rf = joint_rank([A, F], k, rng)
        good = rj == ra == rf == A.nb == F.nb
        ok &= good
        print("  ghost %-4s %s: %d monomials, rank reduced = %d, rank full = %d, rank [reduced | full] = %d   %s"
              % (ghost, pat, nm, ra, rf, rj, "same space" if good else "DIFFERENT"), flush=True)
print("ALL CHECKS PASSED" if ok else "SOME CHECK FAILED")
