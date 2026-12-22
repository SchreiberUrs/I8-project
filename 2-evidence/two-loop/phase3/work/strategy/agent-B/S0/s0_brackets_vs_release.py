#!/usr/bin/env python3
"""S0, part 1a: the bracket data stored in the release, recomputed with E(5,10).

Strategy agent B, I8 project.

    python3 -B s0_brackets_vs_release.py <extracted D9 packet directory>

Reads (read-only) from the public packet D9-ordinary-ten-wave.zip:
    d9-ordinary-cubic-frames.bin   262 tests: eight neutral (h, a) in the horizontal
                                   four-space, then for each of the 28 pairs the
                                   integers (actual, left, right)
    d9-classical-spin.json         the same, plus the 8 charged-pair mergers per test

and recomputes every stored number with e510.bracket, for the states

    neutral form     C_i = h_i ^ a_i                  at momentum (h_i, 0)
    charged vector   (x, -(l.x)/c)                    at momentum (l, c),  c = +1 or -1
    charged form     (l + c dz) ^ (c x)               at momentum (l, c)

    actual = vertical component of [C_i, C_j]
    Gamma_i = matrix of ad(C_i) on the eight charged states (4 vectors, 4 forms),
              read off as horizontal vector components and as i_{d/dz} of the form
    left  = tr(Gamma_i Gamma_j) at (l, c) = (0, +1)
    right = -tr(Gamma_j Gamma_i) at (l, c) = (-sum h, -1)

It then repeats the comparison with brackets rescaled by constants (g, u) and
reports which constants are compatible with the stored data.
"""
import json, struct, sys
from itertools import combinations
import numpy as np
import e510

def load_frames(path):
    raw = open(path, "rb").read()
    n = struct.unpack("<i", raw[:4])[0]; off = 4; out = []
    for _ in range(n):
        ha = np.frombuffer(raw, dtype="<i4", count=64, offset=off).reshape(8, 8).astype(np.int64); off += 256
        tr = np.frombuffer(raw, dtype="<i4", count=84, offset=off).reshape(28, 3).astype(np.int64); off += 336
        out.append((ha[:, :4], ha[:, 4:], tr))
    assert off == len(raw)
    return out

def up(v4, last=0):
    return np.array(list(v4) + [last], dtype=object)

def neutral_form(h, a):
    return e510.form_from_potential(up(h), up(a))

def charged(l, c, odd, x):
    K = up(l, c)
    if not odd:
        lx = int(np.dot(l, x)); assert lx % c == 0
        return e510.vec(K, up(x, -lx // c))
    return e510.form_from_potential(K, up([c * t for t in x]))

def read_state(s):
    """four numbers of a charged state: horizontal components, or i_{d/dz} of the form"""
    if s[0] == "V": return [int(t) for t in s[2][:4]]
    return [int(t) for t in s[2][4, :4]]

def gamma(C, l, c, g, u):
    G = np.zeros((8, 8), dtype=object)
    for odd in (0, 1):
        for j in range(4):
            x = [int(i == j) for i in range(4)]
            out = e510.bracket(C, charged(l, c, odd, x), g, u)
            T = 1 if out[0] == "F" else 0
            assert T == 1 - odd
            G[4 * T:4 * T + 4, 4 * odd + j] = read_state(out)
    return G

def recompute(h, a, g=1, u=1):
    C = [neutral_form(hi, ai) for hi, ai in zip(h, a)]
    lp = np.zeros(4, dtype=np.int64); lm = -h.sum(axis=0)
    P = [gamma(Ci, lp, 1, g, u) for Ci in C]; M = [gamma(Ci, lm, -1, g, u) for Ci in C]
    rows = []
    for i, j in combinations(range(8), 2):
        z = e510.bracket(C[i], C[j], g, u)
        assert z[0] == "V" and not any(int(t) for t in z[2][:4])
        rows.append([int(z[2][4]), int((P[i] @ P[j]).trace()), -int((M[j] @ M[i]).trace())])
    return np.array(rows, dtype=object), (lp, lm)

def charged_pairs(h, g=1, u=1):
    lp = np.zeros(4, dtype=np.int64); lm = -h.sum(axis=0); out = []
    for q in range(4):
        e = [int(i == q) for i in range(4)]
        for rev in (False, True):
            l = charged(lp, 1, int(rev), e)
            r = charged(lm, -1, int(not rev), e if rev else [-t for t in e])
            b = e510.bracket(l, r, g, u)
            assert b[0] == "F" and int(b[1][4]) == 0
            w = b[2]
            out.append(sorted(([i, j], int(w[i, j])) for i in range(5) for j in range(i + 1, 5) if int(w[i, j])))
    return out

def main(d):
    frames = load_frames(d + "/d9-ordinary-cubic-frames.bin")
    spin = json.load(open(d + "/d9-classical-spin.json"))
    assert len(frames) == 262 == len(spin)
    tot = bad = 0; nz = [0, 0, 0]; cc_tot = cc_bad = 0
    for (h, a, stored), rec in zip(frames, spin):
        mine, _ = recompute(h, a)
        tot += stored.size; bad += int((mine != stored).sum())
        for c in range(3): nz[c] += int((stored[:, c] != 0).sum())
        assert [list(map(int, r)) for r in stored] == rec["neutral_pair_and_two_charged_spin_traces"]
        cp = charged_pairs(h)
        want = [sorted(([int(i), int(j)], int(v)) for (i, j), v in pair) for pair in rec["opposite_pair"]]
        cc_tot += len(cp); cc_bad += sum(x != y for x, y in zip(cp, want))
    print("neutral-neutral bracket and charged traces: %d stored integers, %d mismatches (nonzero: actual %d, left %d, right %d)"
          % (tot, bad, *nz))
    print("charged-charged mergers: %d two-forms, %d mismatches" % (cc_tot, cc_bad))
    # sensitivity to the constants, on the first 20 tests
    print("constants (g, u) compatible with the stored data, on 20 tests:")
    for g, u in ((1, 1), (-1, 1), (1, -1), (-1, -1), (2, 1), (1, 2), (2, 2), (1, 3)):
        ok_a = ok_t = ok_c = True
        for (h, a, stored), rec in list(zip(frames, spin))[:20]:
            mine, _ = recompute(h, a, g, u)
            ok_a &= bool((mine[:, 0] == stored[:, 0]).all()); ok_t &= bool((mine[:, 1:] == stored[:, 1:]).all())
            want = [sorted(([int(i), int(j)], int(v)) for (i, j), v in pair) for pair in rec["opposite_pair"]]
            ok_c &= charged_pairs(h, g, u) == want
        print("   g = %2d, u = %2d:  neutral-neutral %s, traces %s, charged-charged %s" % (g, u, ok_a, ok_t, ok_c))

if __name__ == "__main__":
    main(sys.argv[1])
