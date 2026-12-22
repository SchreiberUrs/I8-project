"""Third, independent check of the 41-dimensional injectivity (NOTE-B-0005-12/13, A8).
Own section generators (random patterns, not B's 41), own flags, own prime (10007).
(1) S7-symmetrized products  minor_4(p1,p2,r1,r2; cols Q) * prod_{7 pairs} [ab]  on conserved
    seven-label rows span a space whose rank saturates at 41 (= character count).
(2) The alternating pair-merger (pull back rows by fusing labels i,j, multiply by the six-row
    determinant and by [ij], sign (-1)^(i+j)) has rank 41 on that space, i.e. is injective.
numpy, exact modular integer arithmetic."""
import itertools, numpy as np, random, sys
P = 10007
rng = random.Random(20261119)
perms = np.array(list(itertools.permutations(range(7))), dtype=np.int64)          # 5040 x 7
quads = list(itertools.combinations(range(7), 4)); qix = {q: n for n, q in enumerate(quads)}
pairs7 = list(itertools.combinations(range(7), 2))
def parity_sort(cols):   # cols: (N,k) -> sorted index tuple id and sign of sorting permutation
    order = np.argsort(cols, axis=1, kind='stable'); srt = np.take_along_axis(cols, order, 1)
    inv = np.zeros(len(cols), dtype=np.int64)
    k = cols.shape[1]
    for a in range(k):
        for b in range(a + 1, k): inv += (cols[:, a] > cols[:, b])
    return srt, np.where(inv % 2 == 0, 1, -1)
def det_mod(M):
    M = [list(map(int, r)) for r in M]; n = len(M); d = 1
    for c in range(n):
        p = next((r for r in range(c, n) if M[r][c] % P), None)
        if p is None: return 0
        if p != c: M[c], M[p] = M[p], M[c]; d = -d
        d = d * M[c][c] % P; inv = pow(M[c][c], -1, P)
        for r in range(c + 1, n):
            f = M[r][c] * inv % P
            if f: M[r] = [(x - f * y) % P for x, y in zip(M[r], M[c])]
    return d % P
def rank_mod(A):
    A = [list(map(lambda x: int(x) % P, r)) for r in A]; rk = 0; ncol = len(A[0])
    for c in range(ncol):
        p = next((r for r in range(rk, len(A)) if A[r][c]), None)
        if p is None: continue
        A[rk], A[p] = A[p], A[rk]; inv = pow(A[rk][c], -1, P)
        for r in range(len(A)):
            if r != rk and A[r][c]:
                f = A[r][c] * inv % P; A[r] = [(x - f * y) % P for x, y in zip(A[r], A[rk])]
        rk += 1
    return rk
def conserved_rows(nrows, n):
    out = []
    for _ in range(nrows):
        r = [rng.randrange(-40, 41) for _ in range(n - 1)]; out.append(r + [-sum(r)])
    return out
def tables(rows4):   # rows4: p1,p2,r1,r2 as 7-vectors
    p1, p2 = rows4[0], rows4[1]
    Bt = np.zeros((7, 7), dtype=np.int64)
    for a in range(7):
        for b in range(7): Bt[a, b] = (p1[a] * p2[b] - p1[b] * p2[a]) % P
    Mt = np.array([int(round(np.linalg.det(np.array([[r[c] for c in q] for r in rows4], dtype=float)))) % P for q in quads], dtype=np.int64)
    return Bt, Mt
def exact_det(M):
    from fractions import Fraction as F
    A = [[F(x) for x in r] for r in M]; n = len(A); d = F(1)
    for c in range(n):
        p = next((r for r in range(c, n) if A[r][c] != 0), None)
        if p is None: return 0
        if p != c: A[c], A[p] = A[p], A[c]; d = -d
        d *= A[c][c]
        for r in range(c + 1, n):
            f = A[r][c] / A[c][c]; A[r] = [x - f * y for x, y in zip(A[r], A[c])]
    return int(d)
def tables_exact(rows4):
    p1, p2 = rows4[0], rows4[1]
    Bt = np.array([[(p1[a] * p2[b] - p1[b] * p2[a]) % P for b in range(7)] for a in range(7)], dtype=np.int64)
    Mt = np.array([exact_det([[r[c] for c in q] for r in rows4]) % P for q in quads], dtype=np.int64)
    return Bt, Mt
# pattern data, permutation-applied once
def pattern_struct(Q, E):
    srt, sg = parity_sort(perms[:, list(Q)])
    qi = np.array([qix[tuple(s)] for s in srt.tolist()], dtype=np.int64)
    A = perms[:, [a for a, b in E]]; Bb = perms[:, [b for a, b in E]]
    return qi, sg, A, Bb
def evaluate(struct, Bt, Mt):
    qi, sg, A, Bb = struct
    v = (Mt[qi] * sg) % P
    for k in range(A.shape[1]):
        v = (v * Bt[A[:, k], Bb[:, k]]) % P
    return int(v.sum() % P)
def random_pattern():
    Q = tuple(sorted(rng.sample(range(7), 4)))
    E = [tuple(rng.sample(range(7), 2)) for _ in range(7)]
    return Q, E
# (1) saturation of the section space
NF = 70
src_flags = [conserved_rows(4, 7) for _ in range(NF)]
src_tabs = [tables_exact(f) for f in src_flags]
pats, structs, cols = [], [], []
chosen_cols = []; tries = 0; extra_after_41 = 0
while tries < 2000:
    tries += 1
    Q, E = random_pattern(); st = pattern_struct(Q, E)
    col = [evaluate(st, *t) for t in src_tabs]
    if not any(col): continue
    if rank_mod(np.array(chosen_cols + [col]).T.tolist()) > len(chosen_cols):
        chosen_cols.append(col); pats.append((Q, E)); structs.append(st)
    elif len(chosen_cols) == 41:
        extra_after_41 += 1
    if len(chosen_cols) == 41 and extra_after_41 >= 40: break
    if len(chosen_cols) > 41: break
print('patterns tried', tries, '; independent sections found:', len(chosen_cols),
      '; further nonzero patterns tested after reaching 41 without raising the rank:', extra_after_41)
chosen = list(range(len(structs)))
# (2) merger on 8-label targets
def merged_value(st, target):   # target: 6 rows in Z^8 (p1,p2,r1..r4)
    tot = 0
    for i, j in itertools.combinations(range(8), 2):
        rest = [k for k in range(8) if k not in (i, j)]
        f = [[a[i] + a[j]] + [a[k] for k in rest] for a in target]     # 6 rows, 7 labels
        w = (-1) ** (i + j) * exact_det([r[:6] for r in f]) * (target[0][i] * target[1][j] - target[0][j] * target[1][i])
        if w % P == 0: continue
        Bt, Mt = tables_exact(f[:4])
        tot = (tot + w * evaluate(st, Bt, Mt)) % P
    return tot
targets = [conserved_rows(6, 8) for _ in range(41)]
Mm = [[merged_value(structs[n], t) for n in chosen] for t in targets]
print('merger 41x41 determinant mod', P, ':', det_mod(Mm), ' rank:', rank_mod(Mm))
