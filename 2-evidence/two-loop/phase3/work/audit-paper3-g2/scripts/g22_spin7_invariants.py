"""Spin(7)-invariants in Lambda^d(S), S the real 8-dim spinor (NOTE-B-0004-2: 'Spin(7)-scalar
parts of Lambda^d 8 occur at d=0,4,8').  spin(7) = span{g_i g_j}, g_i = octonionic Cl(7)
matrices on R^8.  Exact rational ranks."""
import itertools
from fractions import Fraction as Q
triples = ((1,2,3),(1,4,5),(1,7,6),(2,4,6),(2,5,7),(3,4,7),(3,6,5))
mult = {}
for i, j, k in triples:
    for x, y, z in ((i,j,k),(j,k,i),(k,i,j)):
        mult[x, y] = (1, z); mult[y, x] = (-1, z)
def L(i):  # left multiplication by imaginary unit e_i on octonions R^8 (basis e_0..e_7)
    a = [[0]*8 for _ in range(8)]
    for j in range(8):
        if j == 0: s, k = 1, i
        elif j == i: s, k = -1, 0
        else: s, k = mult[i, j]
        a[k][j] = s
    return a
def mm(a, b): return [[sum(a[r][t]*b[t][c] for t in range(8)) for c in range(8)] for r in range(8)]
G = [L(i) for i in range(1, 8)]
I = [[int(r == c) for c in range(8)] for r in range(8)]
for i in range(7):
    for j in range(7):
        s = [[x + y for x, y in zip(r1, r2)] for r1, r2 in zip(mm(G[i], G[j]), mm(G[j], G[i]))]
        assert s == [[-2*(i == j)*v for v in r] for r in I]
gens = [mm(G[i], G[j]) for i, j in itertools.combinations(range(7), 2)]
def rank(M):
    A = [[Q(x) for x in r] for r in M]; rk = 0
    for c in range(len(A[0]) if A else 0):
        p = next((r for r in range(rk, len(A)) if A[r][c] != 0), None)
        if p is None: continue
        A[rk], A[p] = A[p], A[rk]
        for r in range(len(A)):
            if r != rk and A[r][c] != 0:
                f = A[r][c] / A[rk][c]; A[r] = [x - f*y for x, y in zip(A[r], A[rk])]
        rk += 1
    return rk
res = []
for d in range(9):
    basis = list(itertools.combinations(range(8), d)); ix = {b: n for n, b in enumerate(basis)}
    rows = []
    for g in gens:  # derivation action on Lambda^d
        M = [[0]*len(basis) for _ in basis]
        for n, b in enumerate(basis):
            for pos, e in enumerate(b):
                for f in range(8):
                    c = g[f][e]
                    if not c: continue
                    nb = list(b); nb[pos] = f
                    if len(set(nb)) < d: continue
                    perm = sorted(range(d), key=lambda t: nb[t])
                    sgn = 1
                    for x, y in itertools.combinations(range(d), 2):
                        if perm[x] > perm[y]: sgn = -sgn
                    M[ix[tuple(sorted(nb))]][n] += sgn * c
        rows.extend(M)
    dim = len(basis); inv = dim - (rank(rows) if dim else 0)
    res.append((d, dim, inv))
print("(d, dim Lambda^d S, dim Spin(7)-invariants):", res)
