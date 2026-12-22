#!/usr/bin/env python3
"""G1 (classical-sign audit, successor): exact check of the identity behind sgn(K5*U) = -sgn(beta*kappa).

    P8(A) := tr A^4 - (1/4) (tr A^2)^2   on   A = M (+) (-M^T)   (real/vector-representation trace)
    equals  -8 e4(M)  for traceless M  (e4 = sum of principal 4x4 minors = det-normalised fourth Chern form),
and, on rank-one divergence-free pieces M_i = x_i (x) k_i (k_i . x_i = 0), the coefficient of t1 t2 t3 t4 in
e4(sum t_i M_i) is det(k_a . x_b)_{a,b=1..4}  (B's c5 factor), so the coefficient in P8 is -8 det(k_a . x_b).
Entries are commuting scalars: the curvature entries are 2-forms, which commute, so the identity is the same.
Controls that must FAIL: tr A^4 alone; coefficient 1/2 in place of 1/4.
Exact rational arithmetic; one core; seconds.   python3 -I -B G1_c4_identity.py [seed] [cases]
"""
import sys, random, itertools
from fractions import Fraction as Fr

def matmul(A, B):
    n = len(A); m = len(B[0]); k = len(B)
    return [[sum(A[i][l] * B[l][j] for l in range(k)) for j in range(m)] for i in range(n)]
def tr(A): return sum(A[i][i] for i in range(len(A)))
def det(A):
    A = [row[:] for row in A]; n = len(A); d = Fr(1)
    for c in range(n):
        p = next((r for r in range(c, n) if A[r][c] != 0), None)
        if p is None: return Fr(0)
        if p != c: A[c], A[p] = A[p], A[c]; d = -d
        d *= A[c][c]
        for r in range(c + 1, n):
            f = A[r][c] / A[c][c]
            for j in range(c, n): A[r][j] -= f * A[c][j]
    return d
def e4(M):
    n = len(M); s = Fr(0)
    for S in itertools.combinations(range(n), 4):
        s += det([[M[i][j] for j in S] for i in S])
    return s
def block(M):
    n = len(M); A = [[Fr(0)] * (2 * n) for _ in range(2 * n)]
    for i in range(n):
        for j in range(n):
            A[i][j] = M[i][j]; A[n + i][n + j] = -M[j][i]
    return A
def P8(A, c=Fr(1, 4), only4=False):
    A2 = matmul(A, A); A4 = matmul(A2, A2)
    return tr(A4) if only4 else tr(A4) - c * tr(A2) ** 2
def add(*Ms):
    n = len(Ms[0]); return [[sum(M[i][j] for M in Ms) for j in range(n)] for i in range(n)]
def multilinear(f, Ms):
    tot = Fr(0)
    for r in range(1, 5):
        for S in itertools.combinations(range(4), r):
            tot += (-1) ** (4 - r) * f(add(*[Ms[i] for i in S]))
    return tot

def main():
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 7; N = int(sys.argv[2]) if len(sys.argv) > 2 else 30
    rnd = random.Random(seed); n = 5
    ok_full = ok_ml = 0; ctrl4 = set(); ctrl2 = set()
    for _ in range(N):
        M = [[Fr(rnd.randint(-4, 4)) for _ in range(n)] for _ in range(n)]
        M[n - 1][n - 1] = -sum(M[i][i] for i in range(n - 1))           # traceless
        if P8(block(M)) == -8 * e4(M): ok_full += 1
        # rank-one divergence-free pieces
        Ms = []; K = []; X = []
        while len(Ms) < 4:
            k = [Fr(rnd.randint(-3, 3)) for _ in range(n)]; x = [Fr(rnd.randint(-3, 3)) for _ in range(n)]
            j = next((j for j in range(n) if k[j] != 0), None)
            if j is None: continue
            x[j] -= sum(k[i] * x[i] for i in range(n)) / k[j]              # enforce k . x = 0
            Ms.append([[x[a] * k[b] for b in range(n)] for a in range(n)]); K.append(k); X.append(x)
        G = det([[sum(K[a][i] * X[b][i] for i in range(n)) for b in range(4)] for a in range(4)])
        mlP = multilinear(lambda Z: P8(block(Z)), Ms); mle = multilinear(e4, Ms)
        if mle == G and mlP == -8 * G: ok_ml += 1
        if G != 0:
            ctrl4.add(multilinear(lambda Z: P8(block(Z), only4=True), Ms) / G)
            ctrl2.add(multilinear(lambda Z: P8(block(Z), c=Fr(1, 2)), Ms) / G)
    print(f"P8(M(+)-M^T) = -8 e4(M), traceless M: {ok_full}/{N}")
    print(f"multilinear: e4 -> det(k.x) and P8 -> -8 det(k.x) on rank-one divergence-free pieces: {ok_ml}/{N}")
    print(f"control tr A^4 alone, ratio to det(k.x): {len(ctrl4)} distinct values; control c=1/2: {len(ctrl2)} distinct values")

if __name__ == "__main__": main()
