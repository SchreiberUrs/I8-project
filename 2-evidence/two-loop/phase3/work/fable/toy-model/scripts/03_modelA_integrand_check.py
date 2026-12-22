"""
03_modelA_integrand_check.py -- independent check of the Model A two-loop integrands.

The integrands used in 02_modelA_sqed3.py are written in terms of the invariants x,y,z after
doing the index and Dirac algebra by hand.  Here the same Feynman rules are evaluated by brute
force with explicit matrices and explicit index sums, in honest integer dimension n:

   * vectors k, l (q = -k-l) with random rational components in n dimensions,
   * explicit gamma matrices (Pauli matrices for n=3; tensor-product construction otherwise),
     trace normalised to tr 1 = 2,
   * explicit n x n propagator matrices Delta_mu_nu(p).

For n = 3 this checks the DRED integrand (D_s = 3); for n = 2, 4, 5, 6 it checks the D_s-dependence
of the continued integrand (the integrand is linear in D_s, so two values would suffice).
All arithmetic is exact (rational).
"""
import random
import sympy as sp
from sympy import Rational as R, I as im, eye, zeros, Matrix
from sympy.physics.quantum import TensorProduct as TP

from engine import x, y, z, Den
import importlib
modA = importlib.import_module("02_modelA_sqed3")

s1 = Matrix([[0, 1], [1, 0]]); s2 = Matrix([[0, -im], [im, 0]]); s3 = Matrix([[1, 0], [0, -1]])


def gammas(n):
    """hermitian Euclidean gamma matrices in n dimensions, {g_a, g_b} = 2 delta_ab."""
    m = n // 2
    if m == 0:
        return [Matrix([[1]])][:n]
    gs = []
    for i in range(m):
        pre = [s3] * i
        post = [eye(2)] * (m - i - 1)
        for s in (s1, s2):
            fac = pre + [s] + post
            g = fac[0]
            for f in fac[1:]:
                g = TP(g, f)
            gs.append(g)
    if n % 2:
        fac = [s3] * m
        g = fac[0]
        for f in fac[1:]:
            g = TP(g, f)
        gs.append(g)
    return gs


def check_dimension(n, trials=3, seed=1):
    random.seed(seed + n)
    g = gammas(n)
    dim = g[0].shape[0]
    norm = R(2, dim)                      # tr 1 = 2
    for a in range(n):
        for b in range(n):
            assert (g[a] * g[b] + g[b] * g[a]) == 2 * (1 if a == b else 0) * eye(dim)
    e_, M_, a_ = R(7, 5), R(3, 2), R(4, 3)     # numerical values of e, M, a
    xi_ = a_ ** 2
    worst = 0
    for _ in range(trials):
        k = [R(random.randint(-9, 9), random.randint(1, 5)) for _ in range(n)]
        l = [R(random.randint(-9, 9), random.randint(1, 5)) for _ in range(n)]
        q = [-(k[i] + l[i]) for i in range(n)]
        dot = lambda u, w: sum(u[i] * w[i] for i in range(n))
        X, Y, Z = dot(k, k), dot(l, l), dot(q, q)
        sl = lambda p: sum((p[i] * g[i] for i in range(n)), zeros(dim))

        def Delta(p):
            p2 = dot(p, p)
            return Matrix(n, n, lambda i, j: ((1 if i == j else 0) - p[i] * p[j] / p2) / (p2 + M_ ** 2)
                          + xi_ * p[i] * p[j] / (p2 * (p2 + xi_ * M_ ** 2)))

        Dk, Dl, Dq = Delta(k), Delta(l), Delta(q)
        brute = {}
        brute['a: h-A-A sunset'] = -e_ ** 2 * M_ ** 2 * sum(Dk[i, j] * Dl[i, j] for i in range(n) for j in range(n)) / Z
        kml = [k[i] - l[i] for i in range(n)]
        brute['b: A-h-G sunset'] = -R(1, 2) * e_ ** 2 * sum(kml[i] * Dq[i, j] * kml[j] for i in range(n) for j in range(n)) / (X * (Y + xi_ * M_ ** 2))
        S2 = -im * sl(l) / Y                      # <chi2 chibar2>(l), massless
        S1 = im * sl(k) / (X + M_ ** 2)           # <chi1 chibar1>(-k)
        tr = lambda m_: norm * m_.trace()
        brute['c: A-chi1-chi2 sunset'] = -R(1, 2) * e_ ** 2 * sum(Dq[i, j] * tr(g[i] * S2 * g[j] * S1) for i in range(n) for j in range(n))
        Sxx_l = -im * sl(l) / (Y + M_ ** 2); Sll_mk = im * sl(k) / (X + M_ ** 2)
        Sxl_l = M_ * eye(dim) / (Y + M_ ** 2); Sxl_mk = M_ * eye(dim) / (X + M_ ** 2)
        brute['d: h-lambda-chi1 sunset'] = -R(1, 2) * e_ ** 2 * (-1) * (tr(Sxx_l * Sll_mk) + tr(Sxl_l * Sxl_mk)) / Z
        brute['e: G-lambda-chi2 sunset'] = -R(1, 2) * e_ ** 2 * (-1) * tr(S2 * Sll_mk) / (Z + xi_ * M_ ** 2)
        brute['f: h-ghost-ghost sunset'] = R(1, 2) * xi_ ** 2 * e_ ** 2 * M_ ** 2 / (Z * (X + xi_ * M_ ** 2) * (Y + xi_ * M_ ** 2))
        trD = lambda p2: (n - 1) / (p2 + M_ ** 2) + xi_ / (p2 + xi_ * M_ ** 2)
        brute['h: figure-eight'] = R(1, 2) * e_ ** 2 * trD(X) * (1 / Y + 1 / (Y + xi_ * M_ ** 2))

        Dg = modA.diagrams(Ds=n)
        for name, expr in Dg.items():
            val = expr.subs({modA.e: e_, modA.M: M_, modA.a: a_})
            val = val.replace(Den, lambda v, msq: 1 / (v + msq)).subs({x: X, y: Y, z: Z})
            diff = sp.nsimplify(sp.simplify(val - brute[name]))
            worst = max(worst, abs(diff))
            assert diff == 0, (n, name, val, brute[name])
    return worst


if __name__ == "__main__":
    for n in (3, 2, 4, 5, 6):
        w = check_dimension(n)
        print("n = %d : all 7 diagram integrands agree exactly with brute-force matrices/index sums (max |diff| = %s)%s"
              % (n, w, "   <- DRED integrand (D_s = 3)" if n == 3 else ""))
    print("PASS")
