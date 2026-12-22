#!/usr/bin/env python3
"""
M01_lemmas_check.py -- exact check of the algebraic lemmas of REPORT-ck-measure (Sec. 3).

Model: a Z2-graded vector space E = E_even + E_odd over Q, split into "momentum blocks"
kappa = 1..NB.  On block kappa:
  * Q        : odd, Q^2 = 0, acyclic (the off-shell situation, k^2 != 0),
  * box      : the scalar c_kappa != 0   (so [box, anything block-diagonal] = 0),
  * b        : odd, {Q,b} = box, with b^2 != 0   (b = c_kappa * h, h a generic homotopy),
  * b'       : a second, independent operator of the same kind.
Nothing else is assumed.  All arithmetic is exact (fractions.Fraction).

Statements checked (graded commutators; [X,Y] = XY - (-1)^{|X||Y|} YX):
  A   h' - h = [Q, h h']                for h = b/box, h' = b'/box
  B1  [Q, b^2] = 0,   b^2 != 0
  B2  {Q, b^3} = box b^2 ,   b^2 = {Q, b^3/box}
  C1  ht := b Q b / box^2  satisfies {Q, ht} = 1 and ht^2 = 0
  C2  h - ht = b^2 Q / box^2 = [Q, b^3 Q / box^3]         (CK Fig. 1 identity fails by this)
  C3  P1 = hQ and P2 = Qh are complementary projectors; im(ht) = im(hQ); b h != 0 (slice ker b
      not preserved by h) while ht maps into im(hQ) and ht restricted to im Q inverts Q
  D   every Q-closed operator X is exact: X = [Q, hX]
  E   general primitive: for any odd closed Delta, Delta = [Q, h Delta]; and the
      telescoping identity for a closed chain (cyclic trace) with one propagator changed
"""
import sys, random, json, hashlib
from fractions import Fraction as F

random.seed(int(sys.argv[1]) if len(sys.argv) > 1 else 20261121)
N = 4          # even dim = odd dim = N per block
NB = 3         # number of momentum blocks
K = 2          # rank parameter of the canonical differential

def zeros(n, m): return [[F(0)] * m for _ in range(n)]
def eye(n):
    M = zeros(n, n)
    for i in range(n): M[i][i] = F(1)
    return M
def mul(A, B):
    n, m, p = len(A), len(B), len(B[0])
    C = zeros(n, p)
    for i in range(n):
        Ai = A[i]
        for k in range(m):
            a = Ai[k]
            if a:
                Bk = B[k]
                Ci = C[i]
                for j in range(p):
                    if Bk[j]: Ci[j] += a * Bk[j]
    return C
def add(A, B, s=1): return [[a + s * b for a, b in zip(ra, rb)] for ra, rb in zip(A, B)]
def sub(A, B): return add(A, B, -1)
def scal(c, A): return [[c * a for a in r] for r in A]
def is_zero(A): return all(a == 0 for r in A for a in r)
def eq(A, B): return is_zero(sub(A, B))
def trace(A): return sum(A[i][i] for i in range(len(A)))

def rand_inv(n):
    while True:
        M = [[F(random.randint(-3, 3)) for _ in range(n)] for _ in range(n)]
        Minv = inverse(M)
        if Minv is not None: return M, Minv
def inverse(M):
    n = len(M)
    A = [row[:] + e[:] for row, e in zip(M, eye(n))]
    for c in range(n):
        p = next((r for r in range(c, n) if A[r][c] != 0), None)
        if p is None: return None
        A[c], A[p] = A[p], A[c]
        pv = A[c][c]
        A[c] = [a / pv for a in A[c]]
        for r in range(n):
            if r != c and A[r][c] != 0:
                f = A[r][c]
                A[r] = [a - f * b for a, b in zip(A[r], A[c])]
    return [row[n:] for row in A]
def rank(M):
    A = [r[:] for r in M]
    rk = 0
    rows, cols = len(A), len(A[0])
    for c in range(cols):
        p = next((r for r in range(rk, rows) if A[r][c] != 0), None)
        if p is None: continue
        A[rk], A[p] = A[p], A[rk]
        pv = A[rk][c]
        A[rk] = [a / pv for a in A[rk]]
        for r in range(rows):
            if r != rk and A[r][c] != 0:
                f = A[r][c]
                A[r] = [a - f * b for a, b in zip(A[r], A[rk])]
        rk += 1
    return rk

# ---- one block: basis = (even e_1..e_N, odd f_1..f_N) -------------------------------------
def block_embed(Mee, Meo, Moe, Moo):
    n = N
    M = zeros(2 * n, 2 * n)
    for i in range(n):
        for j in range(n):
            M[i][j] = Mee[i][j]; M[i][n + j] = Meo[i][j]
            M[n + i][j] = Moe[i][j]; M[n + i][n + j] = Moo[i][j]
    return M

def canonical_Q_h():
    # Q e_i = f_i (i<K), Q f_j = e_j (j>=K);   h0 f_i = e_i (i<K), h0 e_j = f_j (j>=K)
    Z = zeros(N, N)
    Boe = zeros(N, N); Aeo = zeros(N, N); H_eo = zeros(N, N); H_oe = zeros(N, N)
    for i in range(K): Boe[i][i] = F(1); H_eo[i][i] = F(1)
    for j in range(K, N): Aeo[j][j] = F(1); H_oe[j][j] = F(1)
    Q = block_embed(Z, Aeo, Boe, Z)
    h0 = block_embed(Z, H_eo, H_oe, Z)
    return Q, h0

def rand_even():
    Z = zeros(N, N)
    return block_embed([[F(random.randint(-2, 2)) for _ in range(N)] for _ in range(N)], Z, Z,
                       [[F(random.randint(-2, 2)) for _ in range(N)] for _ in range(N)])
def rand_odd():
    Z = zeros(N, N)
    return block_embed(Z, [[F(random.randint(-2, 2)) for _ in range(N)] for _ in range(N)],
                       [[F(random.randint(-2, 2)) for _ in range(N)] for _ in range(N)], Z)

def gcomm(X, pX, Y, pY):
    s = -1 if (pX and pY) else 1
    return sub(mul(X, Y), scal(F(s), mul(Y, X)))

def direct_sum(blocks):
    n = sum(len(b) for b in blocks)
    M = zeros(n, n); o = 0
    for b in blocks:
        for i in range(len(b)):
            for j in range(len(b)):
                M[o + i][o + j] = b[i][j]
        o += len(b)
    return M

res = {}
Qs, bs, bps, boxes, boxinvs = [], [], [], [], []
cs = [F(2), F(-3), F(5, 7)][:NB]
for kappa in range(NB):
    Q0, h0 = canonical_Q_h()
    g0, g0i = rand_inv(N); g1, g1i = rand_inv(N)
    Z = zeros(N, N)
    g = block_embed(g0, Z, Z, g1); gi = block_embed(g0i, Z, Z, g1i)
    Q = mul(g, mul(Q0, gi)); h = mul(g, mul(h0, gi))
    # generic homotopies: h + [Q, Y], Y even
    Y1, Y2 = rand_even(), rand_even()
    h1 = add(h, gcomm(Q, 1, Y1, 0)); h2 = add(h, gcomm(Q, 1, Y2, 0))
    c = cs[kappa]
    Qs.append(Q); bs.append(scal(c, h1)); bps.append(scal(c, h2))
    boxes.append(scal(c, eye(2 * N))); boxinvs.append(scal(1 / c, eye(2 * N)))
Q = direct_sum(Qs); b = direct_sum(bs); bp = direct_sum(bps)
box = direct_sum(boxes); boxi = direct_sum(boxinvs)
I = eye(len(Q))
ac = lambda X, Y: add(mul(X, Y), mul(Y, X))           # anticommutator of two odd operators
cm = lambda X, Y: sub(mul(X, Y), mul(Y, X))           # commutator (one of them even)

res["setup: Q^2 = 0"] = is_zero(mul(Q, Q))
res["setup: acyclic (rank Q = dim/2)"] = (rank(Q) == len(Q) // 2)
res["setup: {Q,b} = box"] = eq(ac(Q, b), box)
res["setup: {Q,b'} = box"] = eq(ac(Q, bp), box)
res["setup: [box,b] = 0"] = is_zero(cm(box, b))
b2 = mul(b, b); b3 = mul(b2, b)
res["B1: b^2 != 0"] = (not is_zero(b2))
res["B1: [Q,b^2] = 0"] = is_zero(cm(Q, b2))
res["B2: {Q,b^3} = box b^2"] = eq(ac(Q, b3), mul(box, b2))
res["B2: b^2 = {Q, b^3/box}"] = eq(ac(Q, mul(b3, boxi)), b2)
h = mul(b, boxi); hp = mul(bp, boxi)
res["A: h' - h = [Q, h h']"] = eq(sub(hp, h), cm(Q, mul(h, hp)))
res["A: b'/box - b/box = [Q, b b'/box^2]"] = eq(sub(hp, h), cm(Q, mul(mul(b, bp), mul(boxi, boxi))))
bQb = mul(b, mul(Q, b)); boxi2 = mul(boxi, boxi); boxi3 = mul(boxi2, boxi)
ht = mul(bQb, boxi2)
res["C1: {Q, bQb/box^2} = 1"] = eq(ac(Q, ht), I)
res["C1: (bQb)^2 = 0"] = is_zero(mul(bQb, bQb))
res["C1: h^2 != 0 (b/box is not square-zero)"] = (not is_zero(mul(h, h)))
res["C2: h - ht = b^2 Q/box^2"] = eq(sub(h, ht), mul(mul(b2, Q), boxi2))
res["C2: b^2 Q/box^2 = [Q, b^3 Q/box^3]"] = eq(mul(mul(b2, Q), boxi2), cm(Q, mul(mul(b3, Q), boxi3)))
res["C2: h h~ = b^2/box^2 - b^3 Q/box^3"] = eq(mul(h, ht), sub(mul(b2, boxi2), mul(mul(b3, Q), boxi3)))
P1 = mul(h, Q); P2 = mul(Q, h)
res["C3: P1^2 = P1, P2^2 = P2"] = eq(mul(P1, P1), P1) and eq(mul(P2, P2), P2)
res["C3: P1 + P2 = 1, P1 P2 = P2 P1 = 0"] = eq(add(P1, P2), I) and is_zero(mul(P1, P2)) and is_zero(mul(P2, P1))
res["C3: b h != 0 (ker b not preserved by b/box)"] = (not is_zero(mul(b, h)))
res["C3: P1 ht = ht (ht maps into im(hQ))"] = eq(mul(P1, ht), ht)
res["C3: rank ht = rank hQ = dim/2"] = (rank(ht) == rank(P1) == len(Q) // 2)
res["C3: Q ht Q = Q (ht inverts Q on im Q)"] = eq(mul(Q, mul(ht, Q)), Q)
res["C3: ht = h Q h"] = eq(ht, mul(h, mul(Q, h)))
# D: closed operators are exact with primitive hX
blocksZe = [rand_even() for _ in range(NB)]; blocksZo = [rand_odd() for _ in range(NB)]
Ze = direct_sum(blocksZe); Zo = direct_sum(blocksZo)
Xodd = cm(Q, Ze)            # odd closed
Xev = ac(Q, Zo)             # even closed
res["D: odd closed X = [Q, hX]  (hX even: commutator)"] = eq(Xodd, cm(Q, mul(h, Xodd)))
res["D: even closed X = [Q, hX]  (hX odd: anticommutator)"] = eq(Xev, ac(Q, mul(h, Xev)))
res["D: same with ht as homotopy"] = eq(Xev, ac(Q, mul(ht, Xev)))

# E: cyclic chain with one propagator changed.  Vertices V_j: even, Q-closed operators.
# In finite dimensions the supertrace of a graded commutator vanishes exactly (no boundary term),
# so Str(h' V1 h V2 h V3 h V4) - Str(h V1 h V2 h V3 h V4) must equal contact terms only.
# (Four propagators: with the ordinary supertrace an odd word has vanishing supertrace.  In the
#  CK trace the pairing is odd, so odd words survive there; the bookkeeping is the same.)
def parity_matrix():
    P = zeros(len(Q), len(Q))
    for kappa in range(NB):
        o = kappa * 2 * N
        for i in range(N): P[o + i][o + i] = F(1); P[o + N + i][o + N + i] = F(-1)
    return P
Pm = parity_matrix()
strace = lambda X: trace(mul(Pm, X))
def chain(*ops):
    M = ops[0]
    for o in ops[1:]: M = mul(M, o)
    return M
Vs = []
for _ in range(4):
    Zo_ = direct_sum([rand_odd() for _ in range(NB)])
    Vs.append(ac(Q, Zo_))                      # even, closed vertex operators
V1, V2, V3, V4 = Vs
res["E: vertices are Q-closed"] = all(is_zero(cm(Q, V)) for V in Vs)
Kins = mul(h, hp)                              # ghost-number -2 insertion K = h h'
lhs = strace(chain(hp, V1, h, V2, h, V3, h, V4)) - strace(chain(h, V1, h, V2, h, V3, h, V4))
Wd = chain(Kins, V1, h, V2, h, V3, h, V4)      # the K-word (odd operator)
c1 = chain(Kins, V1, V2, h, V3, h, V4)         # contact terms: one further h collapsed by {Q,h} = 1
c2 = chain(Kins, V1, h, V2, V3, h, V4)
c3 = chain(Kins, V1, h, V2, h, V3, V4)
res["E: {Q, K-word} = (h'-h)-word + c1 - c2 + c3  (operator identity)"] = eq(
    ac(Q, Wd), add(add(sub(add(chain(sub(hp, h), V1, h, V2, h, V3, h, V4), c1), c2), c3), zeros(len(Q), len(Q))))
res["E: Str({Q, K-word}) = 0 (finite dim: no boundary term)"] = (strace(ac(Q, Wd)) == 0)
res["E: A[h'] - A[h] = -(Str c1 - Str c2 + Str c3)  (telescoping)"] = (lhs == -(strace(c1) - strace(c2) + strace(c3)))
res["E: the change A[h'] - A[h] is nonzero for generic vertices"] = (lhs != 0)

ok = all(res.values())
for k, v in res.items(): print(("PASS " if v else "FAIL ") + k)
print("ALL PASS" if ok else "SOME FAIL")
out = {"seed": int(sys.argv[1]) if len(sys.argv) > 1 else 20261121, "N": N, "NB": NB, "results": res, "all_pass": ok}
with open(sys.argv[2] if len(sys.argv) > 2 else "/dev/null", "w") as f:
    json.dump(out, f, indent=1)
sys.exit(0 if ok else 1)
