"""
02_gram_threshold.py -- the rank threshold of REPORT-toy-model section 6.3, made exact (T4).

Setting: dimensional reduction in Siegel's sense.  The algebra is done in the integer dimension D, the loop
momenta k, l are continued to d = D - 2 eps.  An identity of the D-dimensional algebra that antisymmetrizes
D+1 slots vanishes in D dimensions but not after d-dimensional integration.  The prototype is the Gram
determinant of the two loop momenta and m = D-1 external vectors v_1..v_m (taken in the d-dimensional space):

   G_{m+2}(k,l,v)  =  G_m(v) * G_2(k_perp, l_perp)                              (Schur complement, exact)
   < G_2(k_perp, l_perp) >  =  n(n-1)/(d(d-1)) * G_2(k,l) ,   n = d - m          (isotropic average over k,l)

so that  < G_{D+1}(k,l,v_1..v_{D-1}) > = (d-D)(d-D+1)/(d(d-1)) * G_2(k,l) * G_{D-1}(v).
With d = D - 2 eps the prefactor is  -2 eps/(D(D-1)) + O(eps^2); multiplied by the overall two-loop pole
rho/eps of the theta graph it leaves the finite local term

        - 2/(D(D-1)) * rho_D[ G_2/(x^a y^b z^c) ] * G_{D-1}(v_1..v_{D-1}) .

The script checks the two displayed identities exactly and tabulates the finite term for D = 3, 5, 11.
"""
import random
from fractions import Fraction as Fr
import sympy as sp
import importlib
res = importlib.import_module("01_theta_residues")

random.seed(11)


def gram(vs):
    return sp.Matrix(len(vs), len(vs), lambda i, j: sum(a * b for a, b in zip(vs[i], vs[j])))


def rvec(N):
    return [sp.Rational(random.randint(-7, 7), random.randint(1, 4)) for _ in range(N)]


ok = True
print("(i) Schur complement  G_{m+2}(k,l,v) = G_m(v) G_2(k_perp,l_perp)  (random rational vectors, exact):")
for m, N in ((2, 4), (2, 6), (4, 6), (4, 8), (4, 9)):
    vs = [rvec(N) for _ in range(m)]
    k, l = rvec(N), rvec(N)
    Gv = gram(vs)
    Ginv = Gv.inv()
    def perp(u):
        coeff = Ginv * sp.Matrix([sum(a * b for a, b in zip(u, w)) for w in vs])
        return [u[i] - sum(coeff[j] * vs[j][i] for j in range(m)) for i in range(N)]
    kp, lp = perp(k), perp(l)
    lhs = gram([k, l] + vs).det()
    rhs = Gv.det() * gram([kp, lp]).det()
    good = sp.simplify(lhs - rhs) == 0
    ok = ok and good
    print("    m=%d external vectors in N=%d dimensions: %s" % (m, N, "PASS" if good else "FAIL"))

print("\n(ii) isotropic average  <G_2(Pk,Pl)> / <G_2(k,l)> = n(n-1)/(N(N-1))  for a rank-n projector P in N dimensions")
print("     (exact Gaussian moments <k_i k_j> = A d_ij, <l_i l_j> = B d_ij, <k_i l_j> = C d_ij; Wick's theorem):")
A, B, C = sp.symbols('A B C')
for N, n in ((4, 2), (6, 2), (7, 3), (8, 4), (9, 5)):
    # random rank-n orthogonal projector with rational entries: P = 1 - V (V^T V)^-1 V^T, V random N x (N-n)
    V = sp.Matrix(N, N - n, lambda i, j: sp.Rational(random.randint(-5, 5), random.randint(1, 3)))
    P = sp.eye(N) - V * (V.T * V).inv() * V.T
    assert P * P == P and P.trace() == n
    trP, trP2 = P.trace(), (P * P).trace()
    # <(Pk.Pk)(Pl.Pl)> = AB trP^2 + 2 C^2 trP2 ;  <(Pk.Pl)^2> = C^2 trP^2 + (AB + C^2) trP2
    num = (A * B * trP ** 2 + 2 * C ** 2 * trP2) - (C ** 2 * trP ** 2 + (A * B + C ** 2) * trP2)
    den = (A * B * N ** 2 + 2 * C ** 2 * N) - (C ** 2 * N ** 2 + (A * B + C ** 2) * N)
    ratio = sp.simplify(num / den)
    good = sp.simplify(ratio - sp.Rational(n * (n - 1), N * (N - 1))) == 0
    ok = ok and good
    print("    N=%d, n=%d: ratio = %s   expected %s   %s" % (N, n, ratio, sp.Rational(n * (n - 1), N * (N - 1)), "PASS" if good else "FAIL"))

print("\n(iii) continuation n = d - (D-1), d = D - 2 eps:")
dd, eps = sp.symbols('d epsilon')
for D in (3, 5, 11):
    pref = (dd - D) * (dd - D + 1) / (dd * (dd - 1))
    lead = sp.series(pref.subs(dd, D - 2 * eps), eps, 0, 2).removeO()
    print("    D=%2d: (d-D)(d-D+1)/(d(d-1)) = %s + O(eps^2)" % (D, sp.factor(lead)))

print("\n(iv) finite local remainder  -2/(D(D-1)) * rho_D[G_2/(x^a y^b z^c)] * G_{D-1}(v)   (measure d^dk/pi^(d/2)):")
x, y, z = res.x, res.y, res.z
for D, sets in ((3, [(2, 2, 1), (3, 1, 1)]), (5, [(3, 2, 2), (3, 3, 1), (4, 2, 1), (5, 1, 1)]), (11, [(5, 4, 4), (6, 4, 3), (5, 5, 3)])):
    for t in sets:
        r = res.rho_poly(D, res.G2, *t)
        fin = sp.Rational(-2, D * (D - 1)) * r
        print("    D=%2d %s: rho[G_2/...] = %-12s  finite term = (%s) * G_%d(v)" % (D, t, r, fin, D - 1))
print("""
Reading: the evanescent Gram factor always meets a nonzero theta-graph residue, so the remainder is nonzero whenever
D-1 independent external vectors can appear twice (or D-1 on each side of a generalized Gram determinant):
   D = 3 : 2 external vectors  -> absent from the two-loop local sectors of the toy models (dimension <= 3);
   D = 5 : 4 external vectors  -> available from three points on (two momenta and polarization vectors);
   D = 11: 10 external vectors -> available from four points on (three momenta and up to eight polarization vectors).""")
print("\nALL CHECKS PASSED" if ok else "\nSOME CHECK FAILED")
