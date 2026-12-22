#!/usr/bin/env python3
"""S0, part 1b: the classical binary matrix of the release, recomputed.

Strategy agent B, I8 project.

    python3 -B s0_binary_replay.py <extracted D9 packet directory> [certificates.zip]

For each of the 262 tests (eight neutral forms C_i = h_i ^ a_i in the horizontal
four-space) and each of the 787 scalar graph coordinates, the entry is

    sum_{p<q} d_pq [ T_g(h_p + h_q) - T_g(h_p) - T_g(h_q) ],

    d_pq = (C_p ^ C_q) / (horizontal volume)   -- the vertical component of the
           E(5,10) bracket [C_p, C_q], recomputed here with e510.bracket;
    T_g(w) = sum over the 720 orderings v of the six remaining forms of
             prod_{i<6} det(h_{v_i}, a_{v_i}, m_{j_i}, m_{k_i}),
             with m_0..m_5 the momenta of those forms in the same order, m_6 = w,
             and (j_i, k_i) the i-th pair of the graph word.

This is the formula of D9.md, section 4, written out as in the packet's D9Upper.cs,
but coded independently (NumPy, no release code).  The d_pq of the second and third
term are the charged-trace values (left + right)/8 of the frames file, which
s0_brackets_vs_release.py recomputes from E(5,10).

The result is compared, entry by entry, with `binary_matrix` of
d9-fixed-inputs.json.gz and, if certificates.zip is given, with `binary` of
local-data.json.gz (the matrix G used in the detector scripts in ../checks).
"""
import gzip, io, json, sys, time, zipfile
from itertools import combinations, permutations
import numpy as np
import e510
from s0_brackets_vs_release import load_frames, neutral_form

PERMS = np.array(list(permutations(range(6))), dtype=np.int64)          # 720 x 6

def det4_table(h, a):
    """t[i, j, k] = det(h_i, a_i, h_j, h_k) for i, j, k in 0..7 (exact, int64)"""
    C = h[:, :, None] * a[:, None, :] - a[:, :, None] * h[:, None, :]    # (8,4,4): h ^ a
    Hw = h[:, None, :, None] * h[None, :, None, :] - h[None, :, :, None] * h[:, None, None, :]   # (8,8,4,4): h_j ^ h_k
    # (C ^ D)_{0123} = C01 D23 - C02 D13 + C03 D12 + C12 D03 - C13 D02 + C23 D01
    idx = [((0, 1), (2, 3), 1), ((0, 2), (1, 3), -1), ((0, 3), (1, 2), 1), ((1, 2), (0, 3), 1), ((1, 3), (0, 2), -1), ((2, 3), (0, 1), 1)]
    t = np.zeros((8, 8, 8), dtype=np.int64)
    for (p, q), (r, s), sg in idx:
        t += sg * C[:, p, q][:, None, None] * Hw[None, :, :, r, s]
    return t

def row(h, a, d, words):
    t = det4_table(h, a)
    nn = np.zeros(len(words), dtype=np.int64); nc = np.zeros(len(words), dtype=np.int64)
    I6 = np.arange(6)
    for p, q in combinations(range(8), 2):
        if d[p, q] == 0: continue
        rest = np.array([i for i in range(8) if i != p and i != q])
        v = rest[PERMS]                                                   # 720 x 6
        # tables A, B, C of shape (720, 6, 7, 7): entry [perm, i, j, k]
        A = np.zeros((720, 6, 7, 7), dtype=np.int64); B = np.zeros_like(A); Cc = np.zeros_like(A)
        core = t[v[:, :, None, None], v[:, None, :, None], v[:, None, None, :]]      # (720,6,6,6)
        A[:, :, :6, :6] = core; B[:, :, :6, :6] = core; Cc[:, :, :6, :6] = core
        x6k = t[v[:, :, None], p, v[:, None, :]]; y6k = t[v[:, :, None], q, v[:, None, :]]     # j = 6: (720,6,6)
        xj6 = t[v[:, :, None], v[:, None, :], p]; yj6 = t[v[:, :, None], v[:, None, :], q]     # k = 6
        A[:, :, 6, :6] = x6k + y6k; B[:, :, 6, :6] = x6k; Cc[:, :, 6, :6] = y6k
        A[:, :, :6, 6] = xj6 + yj6; B[:, :, :6, 6] = xj6; Cc[:, :, :6, 6] = yj6
        for X in (A, B, Cc):
            X[:, :, np.arange(7), np.arange(7)] = 0
        sel = lambda X: X[:, I6[None, :], words[:, :, 0], words[:, :, 1]]                # (720, 787, 6)
        nn += d[p, q] * sel(A).prod(axis=2).sum(axis=0)
        nc -= d[p, q] * (sel(B).prod(axis=2).sum(axis=0) + sel(Cc).prod(axis=2).sum(axis=0))
    return nn, nc

def main(d9, certs=None):
    t0 = time.time()
    frames = load_frames(d9 + "/d9-ordinary-cubic-frames.bin")
    words = np.array([list(map(int, l.split())) for l in open(d9 + "/d9-local-graphs.txt").read().split("\n") if l.strip()],
                     dtype=np.int64).reshape(-1, 6, 2)
    assert words.shape == (787, 6, 2) and words.min() >= 0 and words.max() <= 6
    ref = np.array(json.load(gzip.open(d9 + "/d9-fixed-inputs.json.gz"))["binary_matrix"], dtype=object)
    assert ref.shape == (262, 787)
    NN = np.zeros((262, 787), dtype=np.int64); NC = np.zeros_like(NN); checked_d = 0
    for r, (h, a, stored) in enumerate(frames):
        # d_pq from E(5,10), and the stored charged-trace value
        C = [neutral_form(hi, ai) for hi, ai in zip(h, a)]
        d = np.zeros((8, 8), dtype=np.int64)
        for n, (p, q) in enumerate(combinations(range(8), 2)):
            z = e510.bracket(C[p], C[q]); d[p, q] = int(z[2][4])
            assert d[p, q] == stored[n, 0] and 8 * d[p, q] == stored[n, 1] + stored[n, 2]
            checked_d += 1
        # magnitude guard for int64 products of six factors
        m = int(np.abs(det4_table(h, a)).max()); assert (2 * m) ** 6 * 720 * int(np.abs(d).max() + 1) * 28 < 2 ** 62, "possible overflow"
        NN[r], NC[r] = row(h, a, d, words)
        if r % 40 == 0: print("row %d  (%.0f s)" % (r, time.time() - t0), flush=True)
    mine = NN + NC
    eq = (mine.astype(object) == ref)
    print("entries: %d; equal to binary_matrix of d9-fixed-inputs: %d; different: %d" % (eq.size, int(eq.sum()), int((~eq).sum())))
    print("nonzero entries: neutral-neutral part %d, neutral-charged part %d, sum %d"
          % (np.count_nonzero(NN), np.count_nonzero(NC), np.count_nonzero(mine)))
    att = np.fromfile(d9 + "/d9-upper-attachments.bin", offset=8, dtype="<i8").reshape(262, 2, 787)
    print("the two parts equal the packet's d9-upper-attachments.bin separately:", bool((att[:, 0] == NN).all()), bool((att[:, 1] == NC).all()))
    if certs:
        z = zipfile.ZipFile(certs)
        sep = zipfile.ZipFile(io.BytesIO(z.read("certificates/order3-centered-separation/order3-centered-separation.zip")))
        G = np.array(json.loads(gzip.decompress(sep.read("local-data.json.gz")))["binary"], dtype=object)
        print("equal to `binary` of local-data.json.gz (the matrix G of the detector):", bool((mine.astype(object) == G).all()))
    print("pairs (p, q) whose d_pq was recomputed from E(5,10): %d" % checked_d)
    print("seconds: %.0f" % (time.time() - t0))

if __name__ == "__main__":
    main(*sys.argv[1:3])
