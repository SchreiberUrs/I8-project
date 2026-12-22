"""
03_evanescent_counts.py -- how many independent scalars of degree 2, 3, 4 in the Weyl tensor exist in
D dimensions?  (T4: evanescent structures in the 5D weight-4 and weight-6 sectors.)

In generic dimension there are 1, 2 and 7 independent complete contractions quadratic, cubic and quartic in
the Weyl tensor.  In low dimension some combinations vanish identically, because they contain an
antisymmetrization over more than D indices (the cubic and quartic Lovelock combinations and their relatives).
Such combinations are EVANESCENT operators: legitimate in d dimensions, zero in D.  Their number is
   (rank in generic dimension) - (rank in D).

Method (exact): work over the prime field F_p, p = 1000003.
 * random algebraic Weyl tensors: random tensor -> Riemann symmetries (pair antisymmetry, pair exchange,
   cyclic identity) -> remove all traces;  symmetries and tracelessness are verified;
 * random complete contractions: random perfect matchings of the 4n index slots without pairs inside one
   tensor (those vanish by tracelessness);
 * rank over F_p of the matrix [contraction x sample].
A rank computed over F_p from random samples is a lower bound for the true rank and equals it unless an
accidental degeneracy occurs; the ranks are stable under doubling the number of contractions and reproduce the
known generic values 1, 2, 7.
"""
import numpy as np
import random
import sys

P = 1000003


def inv(a):
    return pow(int(a) % P, P - 2, P)


def rand_weyl(D, rng):
    T = rng.integers(0, P, size=(D, D, D, D), dtype=np.int64)
    R = (T - T.transpose(1, 0, 2, 3)) % P
    R = (R - R.transpose(0, 1, 3, 2)) % P
    R = (R + R.transpose(2, 3, 0, 1)) % P
    cyc = (R + R.transpose(0, 2, 3, 1) + R.transpose(0, 3, 1, 2)) % P
    R = (R - cyc * inv(3)) % P
    if D < 3:
        return R * 0
    g = np.eye(D, dtype=np.int64)
    Ric = np.einsum('abcb->ac', R) % P
    S = int(np.trace(Ric)) % P
    gR = (np.einsum('ac,bd->abcd', g, Ric) - np.einsum('ad,bc->abcd', g, Ric)
          - np.einsum('bc,ad->abcd', g, Ric) + np.einsum('bd,ac->abcd', g, Ric)) % P
    gg = (np.einsum('ac,bd->abcd', g, g) - np.einsum('ad,bc->abcd', g, g)) % P
    W = (R - gR * inv(D - 2) + gg * (S * inv((D - 1) * (D - 2)) % P)) % P
    # checks: symmetries, cyclic identity, tracelessness
    assert not ((W + W.transpose(1, 0, 2, 3)) % P).any()
    assert not ((W - W.transpose(2, 3, 0, 1)) % P).any()
    assert not ((W + W.transpose(0, 2, 3, 1) + W.transpose(0, 3, 1, 2)) % P).any()
    assert not (np.einsum('abcb->ac', W) % P).any()
    return W


def random_matching(n, rnd):
    """perfect matching of the slots (t,i), no pair inside one tensor"""
    while True:
        slots = [(t, i) for t in range(n) for i in range(4)]
        rnd.shuffle(slots)
        pairs = [(slots[2 * j], slots[2 * j + 1]) for j in range(2 * n)]
        if all(a[0] != b[0] for a, b in pairs):
            return pairs


def evaluate(pairs, n, W):
    label = {}
    for pid, (a, b) in enumerate(pairs):
        label[a] = pid; label[b] = pid
    adj = {t: set() for t in range(n)}
    for a, b in pairs:
        adj[a[0]].add(b[0]); adj[b[0]].add(a[0])
    seen, total = set(), 1
    for start in range(n):
        if start in seen:
            continue
        cur = W.copy()
        labs = [label[(start, i)] for i in range(4)]
        seen.add(start)
        frontier = True
        while frontier:
            frontier = False
            for t in range(n):
                if t in seen:
                    continue
                tl = [label[(t, i)] for i in range(4)]
                common = [x for x in tl if x in labs]
                if not common:
                    continue
                ax_cur = [labs.index(x) for x in common]
                ax_w = [tl.index(x) for x in common]
                cur = np.tensordot(cur, W, axes=(ax_cur, ax_w)) % P
                labs = [x for x in labs if x not in common] + [x for x in tl if x not in common]
                seen.add(t)
                frontier = True
        assert not labs
        total = (total * int(cur)) % P
    return total


def rank_mod_p(M):
    M = [row[:] for row in M]
    r = 0
    ncol = len(M[0]) if M else 0
    for c in range(ncol):
        piv = next((i for i in range(r, len(M)) if M[i][c] % P), None)
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        iv = inv(M[r][c])
        M[r] = [(v * iv) % P for v in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c] % P:
                f = M[i][c]
                M[i] = [(vi - f * vr) % P for vi, vr in zip(M[i], M[r])]
        r += 1
    return r


def count(D, n, nmatch, nsamp, seed):
    rnd = random.Random(seed + 100 * D + n)
    rng = np.random.default_rng(seed + 100 * D + n)
    Ws = [rand_weyl(D, rng) for _ in range(nsamp)]
    matchings = [random_matching(n, rnd) for _ in range(nmatch)]
    rows = [[evaluate(m, n, W) for W in Ws] for m in matchings]
    return rank_mod_p(rows[: nmatch // 2]), rank_mod_p(rows)


if __name__ == "__main__":
    dims = [3, 4, 5, 6, 7, 8, 9]
    table = {}
    for n, nmatch in ((2, 20), (3, 120), (4, 400)):
        for D in dims:
            if n == 4 and D == 9:
                continue
            r_half, r_full = count(D, n, nmatch, 12, seed=2026)
            table[(n, D)] = (r_half, r_full)
            sys.stdout.flush()
    generic = {2: 1, 3: 2, 4: 7}
    print("independent complete contractions of n Weyl tensors in D dimensions (rank over F_p; half / all contractions):")
    print("   D :   " + "   ".join("%5d" % D for D in dims))
    for n in (2, 3, 4):
        print("  n=%d:   " % n + "   ".join(("%2d/%-2d" % table[(n, D)]) if (n, D) in table else "  -  " for D in dims))
    print("\nevanescent combinations (generic rank minus rank in D):")
    for n in (3, 4):
        print("  n=%d:   " % n + "   ".join(("%5d" % (generic[n] - table[(n, D)][1])) if (n, D) in table else "  -  " for D in dims))
    stable = all(a == b for a, b in table.values())
    gen_ok = table[(2, 8)][1] == 1 and table[(3, 8)][1] == 2 and table[(4, 8)][1] == 7 and table[(2, 3)][1] == 0
    print("\nranks stable under doubling the number of contractions:", "PASS" if stable else "FAIL")
    print("generic values 1, 2, 7 reproduced at D = 8, and Weyl = 0 in D = 3:", "PASS" if gen_ok else "FAIL")
    print("""
Reading for D = 5 (weights refer to the 5D counting, curvature^n has 2n derivatives, weight 2n-2):
   weight 2 (n=2): 1 scalar, none evanescent           [the Weyl^2 term of the deformation]
   weight 4 (n=3): %d scalar(s), %d evanescent          [order beta^2]
   weight 6 (n=4): %d scalars,   %d evanescent          [order beta^3 and two loops]
so the purely gravitational part of the 5D weight-6 sector already contains operators that vanish identically
in five dimensions but not in d dimensions.""" % (table[(3, 5)][1], 2 - table[(3, 5)][1], table[(4, 5)][1], 7 - table[(4, 5)][1]))
