"""Independent character check of the 41 (seven-field) and 877 (eight-field) Bose section
counts of B4/NOTE-B-0005-10/12, and of the GL7 dimension 35,135,100.
Schur functor of the standard (n-1)-dim representation of S_n evaluated by Jacobi-Trudi
with h_k = [t^k] (1-t) / prod_cycles (1-t^L).  Exact integers."""
import itertools, math
from fractions import Fraction as Q
from collections import Counter
def partitions_cycle_types(n):
    def gen(n, m):
        if n == 0: yield []; return
        for k in range(min(n, m), 0, -1):
            for r in gen(n - k, k): yield [k] + r
    return list(gen(n, n))
def class_size(n, ct):
    c = Counter(ct); d = 1
    for L, m in c.items(): d *= L ** m * math.factorial(m)
    return math.factorial(n) // d
def h_series(ct, N):
    s = [0] * (N + 1); s[0] = 1
    for L in ct:   # multiply by 1/(1-t^L)
        for k in range(L, N + 1): s[k] += s[k - L]
    # multiply by (1 - t): remove trivial eigenvalue
    return [s[k] - (s[k - 1] if k else 0) for k in range(N + 1)]
def det(M):
    M = [[Q(x) for x in r] for r in M]; n = len(M); d = Q(1)
    for c in range(n):
        p = next((r for r in range(c, n) if M[r][c] != 0), None)
        if p is None: return 0
        if p != c: M[c], M[p] = M[p], M[c]; d = -d
        d *= M[c][c]
        for r in range(c + 1, n):
            f = M[r][c] / M[c][c]; M[r] = [a - f * b for a, b in zip(M[r], M[c])]
    return int(d)
def schur_char(lam, ct):
    N = sum(lam) + len(lam); h = h_series(ct, N)
    H = lambda k: 0 if k < 0 else h[k]
    l = len(lam)
    return det([[H(lam[i] - i + j) for j in range(l)] for i in range(l)])
def sign(ct): return (-1) ** sum(L - 1 for L in ct)
def mults(n, lam):
    triv = sgn = 0
    for ct in partitions_cycle_types(n):
        ch = schur_char(lam, ct); c = class_size(n, ct)
        triv += c * ch; sgn += c * ch * sign(ct)
    f = math.factorial(n); assert triv % f == 0 and sgn % f == 0
    return triv // f, sgn // f, schur_char(lam, [1] * n)
for n, lam in [(7, (8, 8, 1, 1)), (7, (9, 9, 2, 2, 1, 1)), (8, (9, 9, 1, 1, 0, 0)), (8, (10, 10, 2, 2, 1, 1))]:
    lam = tuple(x for x in lam if x)
    t, s, dim = mults(n, lam)
    print(f"S_{n} on S_{lam}(standard {n-1}-dim): dim={dim}, trivial mult={t}, sign mult={s}")
