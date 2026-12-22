#!/usr/bin/env python3
"""S0, parts 1c and 2: the released unit quintic against E(5,10) and against c_4.

Strategy agent B, I8 project.      python3 -B s0_quintic.py

No input files.  Random integer momenta and polarizations in the five-plane.

 T0  transcription check: `opened` equals `open_at` (the release asserts this).
 T1  symmetry of the quintic under exchange of legs; independence of the potential
     of a form leg modulo its momentum.
 T2  the cubic of the release in its second coding (`open_at` on two legs) against
     e510.bracket, in the three type blocks.
 T3  part 2: track D's candidate, gamma ^ c_4(dd mu), against the quintic on one
     form and four vectors.
 T3b control: the same comparison for gamma ^ X(dd mu) with X = p_1^2, p_2 and two
     combinations; only multiples of p_1^2 - 4 p_2 (that is, of I_8) can match.
 T4  part 1c: the L-infinity relation between the E(5,10) bracket and the quintic,
     in all six sectors (number of form inputs 5, 4, 3, 2, 1, 0), with no fitted
     constants, and its sensitivity to the ratio u/g.

Sign conventions for T4.  A cochain is written as a function of phi = sum eps_i s_i,
with eps_i odd for a vector field and even for a two-form, parameters on the left.
The release's `open_at` is graded commutative in this sense (T1).  Its form outputs
enter with the opposite sign; the release applies the same relative sign when it
sews its tensors.  With that one rule the release's cubic is exactly the coefficient
function of (1/2)[phi, phi] for the E(5,10) bracket, and the relation tested is
Q0(Q1 phi) + Q1(Q0 phi) = 0 for Q0 phi = (1/2)[phi, phi], Q1 phi = quintic(phi^4)/24.
"""
import random
from fractions import Fraction as F
from itertools import combinations, permutations
import numpy as np
import e510
import quintic_release as R

rng = random.Random(20261122)
def rmom():
    while True:
        k = tuple(rng.randrange(-4, 5) for _ in range(5))
        if any(k): return k
def rpol(k, is_vec):
    y = tuple(rng.randrange(-4, 5) for _ in range(5))
    if not is_vec: return y
    j = next(i for i, v in enumerate(k) if v)
    x = list(R.scale(y, k[j])); x[j] -= R.dot(k, y)          # divergence-free part
    return tuple(x)
def legs(types):
    """types: string of 'V'/'F'.  Returns momenta, polarizations, set of vector indices."""
    while True:
        h = [rmom() for _ in types]
        if all(R.det([h[i] for i in c] + [u]) for c in combinations(range(len(h)), 4) for u in R.U[:1]) or True:
            break
    p = [rpol(k, t == "V") for k, t in zip(h, types)]
    return h, p, {i for i, t in enumerate(types) if t == "V"}

def state(t, k, p):
    """my state object from a release-style leg"""
    k = [F(v) for v in k]; p = [F(v) for v in p]
    kk = np.array(k, dtype=object); pp = np.array(p, dtype=object)
    if t == "V":
        assert kk @ pp == 0
        return ("V", kk, pp)
    return ("F", kk, np.outer(kk, pp) - np.outer(pp, kk))
def potential(S):
    """a potential of a closed two-form mode: a = i_e W / (e.K) for a unit e with e.K != 0"""
    j = next(i for i in range(5) if S[1][i] != 0)
    return tuple(F(v) / F(S[1][j]) for v in S[2][j, :])       # (i_e W)_m = W_{j m}
def as_leg(S):
    if S[0] == "V": return tuple(S[1]), tuple(S[2])
    return tuple(S[1]), potential(S)
def vec_of(S):
    """flatten a state for comparison: vector components, or the 10 components of the two-form"""
    if S[0] == "V": return [F(v) for v in S[2]]
    return [F(S[2][i, j]) for i in range(5) for j in range(i + 1, 5)]
def out_state(vals, n_vec_inputs, K):
    """interpret the five numbers returned by open_at: vector if the number of vector inputs is even"""
    K = np.array([F(v) for v in K], dtype=object); v = np.array([F(t) for t in vals], dtype=object)
    if n_vec_inputs % 2 == 0: return ("V", K, v)
    return ("F", K, np.outer(K, v) - np.outer(v, K))

def quintic(Ss):
    """the release's quintic on four of my states -> my state"""
    hp = [as_leg(S) for S in Ss]; h = [a for a, b in hp]; p = [b for a, b in hp]
    vec = {i for i, S in enumerate(Ss) if S[0] == "V"}
    return out_state(R.open_at((0, 1, 2, 3), h, p, vec), len(vec), R.add(*h))

def ratio(a, b):
    """constant c with a = c b for two lists, or None"""
    c = None
    for x, y in zip(a, b):
        if y == 0:
            if x != 0: return None
            continue
        if c is None: c = F(x) / F(y)
        elif F(x) != c * F(y): return None
    return c

def T0():
    n = 0
    for _ in range(60):
        types = rng.choice(["FFFF", "VFFF", "FVFF", "FFVF", "FFFV"])
        h, p, vec = legs(types)
        mask = sum(1 << i for i in vec)
        a = R.opened(tuple(h), tuple(p), mask); b = R.open_at((0, 1, 2, 3), h, p, vec)
        if mask:
            H = R.add(*h); d = [x - y for x, y in zip(a, b)]
            assert all(d[i] * H[j] == d[j] * H[i] for i, j in combinations(range(5), 2)), "opened/open_at differ by more than the momentum"
        else:
            assert tuple(a) == tuple(b), "opened/open_at differ"
        n += 1
    print("T0  `opened` = `open_at` (exactly for four forms, modulo the output momentum with one vector): %d random cases" % n)

def T1():
    n = 0; kinds = {}
    for _ in range(40):
        types = "".join(rng.choice("VF") for _ in range(4))
        h, p, vec = legs(types)
        base = quintic([state(t, k, q) for t, k, q in zip(types, h, p)])
        for i, j in combinations(range(4), 2):
            o = list(range(4)); o[i], o[j] = o[j], o[i]
            sw = quintic([state(types[a], h[a], p[a]) for a in o])
            c = ratio(vec_of(sw), vec_of(base))
            if c is None and not any(vec_of(base)) and not any(vec_of(sw)): continue
            kinds.setdefault(types[i] + types[j] if types[i] <= types[j] else types[j] + types[i], set()).add(c)
            n += 1
        # potential shift on a form leg
        for i, t in enumerate(types):
            if t == "F":
                q = list(p); q[i] = R.add(p[i], R.scale(h[i], rng.randrange(1, 5)))
                sh = quintic([state(tt, k, qq) for tt, k, qq in zip(types, h, q)])
                assert vec_of(sh) == vec_of(base), "quintic depends on the potential beyond the form"
    print("T1  exchange of two legs multiplies the quintic by:", {k: sorted(v) for k, v in sorted(kinds.items())}, "(%d exchanges); potential shifts: no change" % n)

def T2():
    res = {}
    for _ in range(60):
        types = rng.choice(["VV", "VF", "FV", "FF"])
        h, p, vec = legs(types)
        mine = e510.bracket(state(types[0], h[0], p[0]), state(types[1], h[1], p[1]))
        theirs = out_state(R.open_at((0, 1), h, p, vec), len(vec), R.add(*h))
        assert mine[0] == theirs[0]
        res.setdefault(types, set()).add(ratio(vec_of(theirs), vec_of(mine)))
    print("T2  release cubic (second coding, `open_at` on two legs) = c x E(5,10) bracket, c by block:", {k: sorted(v, key=str) for k, v in sorted(res.items())})

def e4(M):
    """fourth elementary symmetric function of the eigenvalues = sum of principal 4-minors"""
    return sum(R.det([[M[i][j] for j in S] for i in S]) for S in combinations(range(5), 4))
def c4_polarized(Ms):
    """coefficient of t1 t2 t3 t4 in c_4(sum t_a M_a), by inclusion and exclusion"""
    tot = 0
    for r in range(1, 5):
        for T in combinations(range(4), r):
            S = [[sum(Ms[a][i][j] for a in T) for j in range(5)] for i in range(5)]
            tot += (-1) ** (4 - r) * e4(S)
    return tot

def T3():
    ratios = set(); n = 0; via_det = set(); fv = set()
    for _ in range(40):
        h, p, vec = legs("VVVV")
        a = tuple(rng.randrange(-4, 5) for _ in range(5))                  # potential of the form leg, momentum -sum
        # track D's candidate on Fourier modes: (dd mu_a)^i_j = x_a^i k_aj (k_a.dz); gamma = a.dz
        Ms = [[[p[q][i] * h[q][j] for j in range(5)] for i in range(5)] for q in range(4)]
        cand = R.det([a] + h) * c4_polarized(Ms)
        assert c4_polarized(Ms) == R.det([[R.dot(x, k) for k in h] for x in p])      # Cauchy-Binet
        out = R.open_at((0, 1, 2, 3), h, p, vec)
        rel = R.dot(out, a)                                                  # pairing of the output vector with the potential
        _, fvout = R.four_vector(list(zip(h, p)))
        fv.add(ratio([F(t) for t in out], [F(t) for t in fvout]))
        if cand == 0 and rel == 0: continue
        ratios.add(F(rel) / F(cand) if cand else None); n += 1
    print("T3  quintic(4 vectors).potential / [det(a,k1..k4) c4_polarized(dd mu)] over %d random cases:" % n, sorted(ratios, key=str))
    print("    `open_at` on four vectors / `four_vector` of the release:", sorted(fv, key=str), "; c4_polarized = det(x_a.k_b) in every case")

def T3b():
    """control for T3: other eight-forms.  With c_1 = 0:  p_1^2 = 4 c_2^2,  p_2 = c_2^2 + 2 c_4,
    so p_1^2 - 4 p_2 = -8 c_4.  On rank-one matrices x_a k_a^T, with t_ab = (k_a.x_b)(k_b.x_a) and
    q_abcd = (k_a.x_b)(k_b.x_c)(k_c.x_d)(k_d.x_a):  polarized c_2^2 = 2 * (sum over the 3 pairings of t t),
    polarized c_4 = (sum over pairings) - (sum over the 6 cyclic orders of q)."""
    vals = {"p1^2": set(), "p2": set(), "p1^2 - 4 p2": set(), "p1^2 - 3 p2": set()}; n = 0
    for _ in range(40):
        h, p, vec = legs("VVVV"); a = tuple(rng.randrange(-4, 5) for _ in range(5))
        t = lambda i, j: R.dot(h[i], p[j]) * R.dot(h[j], p[i])
        pair = t(0, 1) * t(2, 3) + t(0, 2) * t(1, 3) + t(0, 3) * t(1, 2)
        cyc = 0
        for b, c, d in permutations((1, 2, 3)):
            cyc += R.dot(h[0], p[b]) * R.dot(h[b], p[c]) * R.dot(h[c], p[d]) * R.dot(h[d], p[0])
        c2sq = 2 * pair; c4 = pair - cyc
        assert c4 == R.det([[R.dot(x, k) for k in h] for x in p]) == c4_polarized([[[p[q][i] * h[q][j] for j in range(5)] for i in range(5)] for q in range(4)])
        D = R.det([a] + h); rel = R.dot(R.open_at((0, 1, 2, 3), h, p, vec), a)
        if D == 0 or rel == 0: continue
        n += 1
        for name, poly in (("p1^2", 4 * c2sq), ("p2", c2sq + 2 * c4), ("p1^2 - 4 p2", 4 * c2sq - 4 * (c2sq + 2 * c4)), ("p1^2 - 3 p2", 4 * c2sq - 3 * (c2sq + 2 * c4))):
            vals[name].add(F(rel) / F(D * poly) if poly else None)
    print("T3b control, %d random cases: number of distinct values of quintic / [gamma ^ X(dd mu)]:" % n,
          {k: len(v) for k, v in vals.items()}, "; for X = p1^2 - 4 p2 the value is", sorted(vals["p1^2 - 4 p2"], key=str))

def koszul(order, odd):
    """sign of sorting the odd symbols of `order` into increasing order"""
    seq = [i for i in order if odd[i]]
    return (-1) ** sum(1 for a, b in combinations(range(len(seq)), 2) if seq[a] > seq[b])

def Q2(a, b, g=1, u=1):
    """coefficient function of (1/2)[phi, phi] for phi = sum eps_i s_i, parameters on the left:
    (-1)^{|eps_b| |a|} [a, b], with eps odd for a vector field and even for a two-form"""
    out = e510.bracket(a, b, g, u)
    return (out[0], out[1], -out[2]) if (a[0] == "F" and b[0] == "V") else out
def Q4(Ss, w=None):
    """the release's quintic as a coefficient function in the same convention: its form outputs
    change sign (the release applies the same relative sign when it sews, e.g. `sign=1 if mask else -1`
    in d9_mixed.frame_terms).  w: optional weights by number of form inputs (used in the sensitivity test)."""
    out = quintic(Ss)
    c = (-1 if out[0] == "F" else 1) * (1 if w is None else w[sum(S[0] == "F" for S in Ss)])
    return (out[0], out[1], c * out[2])

def linf_defect(S, g=1, u=1, w=None):
    """sum of all terms of the L-infinity relation between the bracket and the quintic on five inputs"""
    odd = [s[0] == "V" for s in S]; tot = None
    for i, j in combinations(range(5), 2):
        rest = [m for m in range(5) if m not in (i, j)]
        v = [koszul([i, j] + rest, odd) * t for t in vec_of(Q4([Q2(S[i], S[j], g, u)] + [S[m] for m in rest], w))]
        tot = v if tot is None else [x + y for x, y in zip(tot, v)]
    for m in range(5):
        rest = [q for q in range(5) if q != m]
        v = [koszul(rest + [m], odd) * t for t in vec_of(Q2(Q4([S[q] for q in rest], w), S[m], g, u))]
        tot = [x + y for x, y in zip(tot, v)]
    return tot

def T4():
    # the release's cubic in its second coding, in the same convention
    n2 = 0
    for _ in range(40):
        types = rng.choice(["VV", "VF", "FV", "FF"]); h, p, vec = legs(types)
        a, b = state(types[0], h[0], p[0]), state(types[1], h[1], p[1])
        theirs = out_state(R.open_at((0, 1), h, p, vec), len(vec), R.add(*h))
        sgn = -1 if theirs[0] == "F" else 1
        assert vec_of(Q2(a, b)) == [sgn * t for t in vec_of(theirs)]; n2 += 1
    print("T4  with form outputs reversed, `open_at` on two legs equals the coefficient function of the E(5,10) bracket: %d cases, all four orders of types" % n2)
    ok = {}; nonzero_terms = 0
    for trial in range(48):
        types = "".join(rng.choice("VF") for _ in range(5)) if trial >= 12 else ("F" * (5 - trial % 6) + "V" * (trial % 6))
        h, p, vec = legs(types); S = [state(t, k, q) for t, k, q in zip(types, h, p)]
        d = linf_defect(S)
        key = types.count("F"); ok.setdefault(key, [0, 0]); ok[key][0] += 1; ok[key][1] += int(not any(d))
        # make sure the test is not vacuous: the two groups of terms are separately nonzero
        odd = [s[0] == "V" for s in S]
        A = None
        for i, j in combinations(range(5), 2):
            rest = [m for m in range(5) if m not in (i, j)]
            v = [koszul([i, j] + rest, odd) * t for t in vec_of(Q4([Q2(S[i], S[j])] + [S[m] for m in rest]))]
            A = v if A is None else [x + y for x, y in zip(A, v)]
        nonzero_terms += int(any(A))
    print("T4  L-infinity relation, no fitted constants: (number of form inputs: cases, exact zeros)",
          {k: tuple(v) for k, v in sorted(ok.items())}, "; cases in which the bracket-inside terms alone are nonzero: %d of 48" % nonzero_terms)
    # sensitivity to u/g: rescale the form-form bracket by u; the relation should fail for the unit quintic
    # and hold again when the block with a forms (all legs in) is rescaled by u^((a-1)/2)
    for g, u in ((1, 2), (1, -1), (3, 3), (2, 8)):
        r = F(u, g)
        w = {0: 1, 1: 1, 2: r, 3: r, 4: r * r}       # by number of form inputs: all-in form count 1,1,3,3,5
        fail = hold = 0
        for trial in range(12):
            types = "F" * (5 - trial % 6) + "V" * (trial % 6)
            h, p, vec = legs(types); S = [state(t, k, q) for t, k, q in zip(types, h, p)]
            fail += int(any(linf_defect(S, g, u)))
            hold += int(not any(linf_defect(S, g, u, w)))
        print("    g = %d, u = %d: unit quintic violates the relation in %d of 12 cases; with blocks rescaled by (u/g)^((a-1)/2) it holds in %d of 12" % (g, u, fail, hold))

def solve_exact(M, b):
    """unique exact solution of the overdetermined system M x = b, or None if inconsistent or not unique"""
    rows = [list(r) + [t] for r, t in zip(M, b)]; n = len(M[0]) if M else 0
    piv = []; r = 0
    for c in range(n):
        k = next((i for i in range(r, len(rows)) if rows[i][c] != 0), None)
        if k is None: return None
        rows[r], rows[k] = rows[k], rows[r]
        rows[r] = [v / rows[r][c] for v in rows[r]]
        for i in range(len(rows)):
            if i != r and rows[i][c] != 0:
                f = rows[i][c]; rows[i] = [v - f * w for v, w in zip(rows[i], rows[r])]
        piv.append(c); r += 1
    if any(row[-1] != 0 for row in rows[r:]): return None
    return [rows[i][-1] for i in range(n)]

if __name__ == "__main__":
    T0(); T1(); T2(); T3(); T3b(); T4()
