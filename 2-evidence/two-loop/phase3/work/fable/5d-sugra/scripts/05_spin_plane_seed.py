"""
05_spin_plane_seed.py -- three small exact checks on the five-dimensional kinematics that the detector of
REPORT-5d (T2, T3) would live on.

 (A) Trace obstruction in D = 5.  With explicit 4x4 gamma matrices: gamma^{12345} is a multiple of the unit
     matrix, tr(gamma^a gamma^b gamma^c gamma^d gamma^e) restricted to distinct indices is c*epsilon^{abcde}
     with c != 0, and sum_f gamma_f gamma^{[n]} gamma^f = (-1)^n (D - 2n) gamma^{[n]}.  For anticommuting
     gammas in d dimensions and a cyclic trace the last identity gives  2 (d - D) tr gamma^{[D]} = 0  for odd D:
     the same statement as Proposition 5.3 of paper 3 for D = 11, here for D = 5.
 (B) Isotropic planes.  In C^5 a maximal isotropic subspace has dimension 2; its orthogonal complement is
     L + (one normal line); L + L* is a nondegenerate 4-plane (the counterpart of the ten-plane of paper 3).
 (C) The characteristic cubic.  The vertex A ^ tr(R ^ R) at lowest order, on complex three-point kinematics in
     the isotropic plane, with h_i = e_i (x) e_i:
         M = eps(a, k1, e1, k2, e2) * [ (k1.k2)(e1.e2) - (k1.e2)(k2.e1) ] .
     It is gauge invariant in each leg and nonzero; the epsilon tensor needs the normal direction, which only a
     polarization can supply.  For comparison the A ^ F ^ F vertex eps(a1, k2, a2, k3, a3) is evaluated on the
     same kinematics.
All arithmetic exact (sympy rationals and Gaussian rationals).  Euclidean signature, complexified.
"""
import itertools
import random
import sympy as sp

I = sp.I
s1 = sp.Matrix([[0, 1], [1, 0]]); s2 = sp.Matrix([[0, -I], [I, 0]]); s3 = sp.Matrix([[1, 0], [0, -1]]); one = sp.eye(2)
kron = sp.kronecker_product
G = [kron(s1, one), kron(s2, one), kron(s3, s1), kron(s3, s2), kron(s3, s3)]
D = 5


def perm_sign(p):
    p = list(p); sgn = 1
    for i in range(len(p)):
        for j in range(i + 1, len(p)):
            if p[i] > p[j]:
                sgn = -sgn
    return sgn


def gprod(idx):
    M = sp.eye(4)
    for i in idx:
        M = M * G[i]
    return M


def eps5(*vecs):
    return sp.Matrix([list(v) for v in vecs]).det()


def dot(u, v):
    return sp.expand(sum(a * b for a, b in zip(u, v)))


if __name__ == "__main__":
    ok = True
    print("(A) spin algebra and trace obstruction in D = 5")
    cl = all((G[a] * G[b] + G[b] * G[a] - 2 * (1 if a == b else 0) * sp.eye(4)).is_zero_matrix for a in range(D) for b in range(D))
    print("    Clifford relations {gamma^a, gamma^b} = 2 delta^{ab}: %s" % ("PASS" if cl else "FAIL"))
    top = gprod(range(D))
    c = top[0, 0]
    is_scalar = (top - c * sp.eye(4)).is_zero_matrix
    print("    gamma^1 gamma^2 gamma^3 gamma^4 gamma^5 = (%s) * 1: %s" % (c, "PASS" if is_scalar and c != 0 else "FAIL"))
    tr_ok = all(sp.simplify(gprod(p).trace() - 4 * c * perm_sign(p)) == 0 for p in itertools.permutations(range(D)))
    print("    tr(gamma^a gamma^b gamma^c gamma^d gamma^e) = %s * epsilon^{abcde} on all 120 orderings of distinct indices: %s" % (4 * c, "PASS" if tr_ok else "FAIL"))
    sand_ok = True
    for n in range(D + 1):
        for idx in itertools.combinations(range(D), n):
            A = gprod(idx)                                   # distinct indices: already antisymmetrized
            lhs = sp.zeros(4, 4)
            for f in range(D):
                lhs += G[f] * A * G[f]
            sand_ok = sand_ok and (lhs - (-1) ** n * (D - 2 * n) * A).is_zero_matrix
    print("    sum_f gamma_f gamma^{[n]} gamma^f = (-1)^n (5 - 2n) gamma^{[n]} for n = 0..5, all index sets: %s" % ("PASS" if sand_ok else "FAIL"))
    d = sp.Symbol('d')
    for Dd in (5, 11):
        fac = sp.factor((-1) ** Dd * (d - 2 * Dd) - d)
        print("    d-dimensional anticommuting gammas + cyclic trace, n = D = %d:  (%s) * tr gamma^{[%d]} = 0" % (Dd, fac, Dd))
        ok = ok and sp.simplify(fac + 2 * (d - Dd)) == 0
    print("    => in D = 5, as in D = 11, the trace that carries the epsilon tensor has no cyclic anticommuting continuation.")
    ok = ok and cl and is_scalar and c != 0 and tr_ok and sand_ok

    print("\n(B) isotropic planes in C^5")
    e = [sp.Matrix([1 if i == j else 0 for j in range(D)]) for i in range(D)]
    k1 = e[0] + I * e[1]; k2 = e[2] + I * e[3]
    k1s = e[0] - I * e[1]; k2s = e[2] - I * e[3]; nrm = e[4]
    iso = all(dot(u, v) == 0 for u in (k1, k2) for v in (k1, k2))
    print("    L = span(e1 + i e2, e3 + i e4) is isotropic: %s" % ("PASS" if iso else "FAIL"))
    Mperp = sp.Matrix([list(k1), list(k2)])                  # v in L^perp  <=>  Mperp v = 0
    perp = Mperp.nullspace()
    in_span = sp.Matrix.hstack(k1, k2, nrm).rank() == 3 and all(sp.Matrix.hstack(k1, k2, nrm, v).rank() == 3 for v in perp)
    print("    dim L^perp = %d and L^perp = L + <e5>: %s" % (len(perp), "PASS" if len(perp) == 3 and in_span else "FAIL"))
    # an isotropic vector in L^perp lies in L:  (x k1 + y k2 + z e5)^2 = z^2
    x, y, z = sp.symbols('x y z')
    v = x * k1 + y * k2 + z * nrm
    max_iso = sp.expand(dot(v, v) - z ** 2) == 0
    print("    (x k1 + y k2 + z e5)^2 = z^2, so no isotropic 3-plane contains L (maximal isotropic dimension 2): %s" % ("PASS" if max_iso else "FAIL"))
    gram = sp.Matrix(4, 4, lambda i, j: dot([k1, k2, k1s, k2s][i], [k1, k2, k1s, k2s][j]))
    print("    Gram determinant of L + L* = span(k1, k2, k1*, k2*): %s (nondegenerate 4-plane); normal line <e5>" % gram.det())
    ok = ok and iso and len(perp) == 3 and in_span and max_iso and gram.det() != 0
    print("    consequence: n null momenta with all k_i.k_j = 0 span at most 2 dimensions; in D = 11 the bound is 5.")

    print("\n(C) the characteristic cubic of A ^ tr(R ^ R) on the isotropic plane")
    random.seed(5)
    rq = lambda: sp.Rational(random.randint(-9, 9), random.randint(1, 5))

    def M_ARR(a, p1, e1, p2, e2):
        return sp.expand(eps5(a, p1, e1, p2, e2) * (dot(p1, p2) * dot(e1, e2) - dot(p1, e2) * dot(p2, e1)))

    nz = 0; gi = True
    for trial in range(6):
        al, be = rq() or 1, rq() or 1
        p1 = al * k1 + rq() * k2                               # two generic momenta in L, p3 = -p1-p2 also in L
        p2 = rq() * k1 + be * k2
        if sp.Matrix.hstack(p1, p2).rank() < 2:
            continue
        p3 = -(p1 + p2)
        # polarizations: transverse and null.  e_i = u_i + (component along e5) + (longitudinal part)
        def pol(p):
            # general solution of p.e = 0 is span(k1, k2, e5, w) with w in L* orthogonal to p
            A_ = sp.Matrix([[dot(p, k1s), dot(p, k2s)]])
            w_c = A_.nullspace()[0]
            w = w_c[0] * k1s + w_c[1] * k2s
            return w, rq() * k1 + rq() * k2
        w1, l1 = pol(p1); w2, l2 = pol(p2); w3, l3 = pol(p3)
        t1, t2 = rq() or 1, rq() or 1
        e1 = w1 + l1                                           # null: w1^2 = 0, w1.L-part: check below
        e2 = w2 + l2
        a = nrm * (rq() or 1) + t1 * w3 + l3                   # vector polarization, needs the normal direction
        assert dot(p1, e1) == 0 and dot(p2, e2) == 0 and dot(p3, a) == 0
        # make graviton polarizations null by adjusting the longitudinal part: e.e = 2 w.l  -> choose l orthogonal to w
        def null_fix(w, p):
            # l = c * p is orthogonal to w and to itself, so e = w + c p is null and transverse
            return w + (rq() or 1) * p
        e1 = null_fix(w1, p1); e2 = null_fix(w2, p2)
        assert dot(e1, e1) == 0 and dot(e2, e2) == 0 and dot(p1, e1) == 0 and dot(p2, e2) == 0
        val = M_ARR(a, p1, e1, p2, e2)
        g_a = M_ARR(a + p3, p1, e1, p2, e2) - val
        g_1 = M_ARR(a, p1, e1 + p1, p2, e2) - val
        g_2 = M_ARR(a, p1, e1, p2, e2 + p2) - val
        gi = gi and g_a == 0 and g_1 == 0 and g_2 == 0
        nz += (val != 0)
        if trial == 0:
            print("    sample value M =", val)
            no_normal = M_ARR(a - a[4] * nrm, p1, e1, p2, e2)
            print("    same with the e5-component of the vector polarization removed: M =", no_normal)
            ok = ok and no_normal == 0
    print("    gauge invariance in all three legs on %d random kinematic points: %s" % (6, "PASS" if gi else "FAIL"))
    print("    nonzero on %d of them: %s" % (nz, "PASS" if nz >= 5 else "FAIL"))
    ok = ok and gi and nz >= 5

    # A ^ F ^ F on the same kinematics
    def M_AFF(a1, a2, a3, p2, p3):
        return sp.expand(eps5(a1, p2, a2, p3, a3))
    p1 = k1 + sp.Rational(2, 3) * k2; p2 = sp.Rational(-1, 2) * k1 + 3 * k2; p3 = -(p1 + p2)
    a1 = nrm + k1s * dot(p1, k2s) - k2s * dot(p1, k1s)
    a2 = 2 * nrm + k1s * dot(p2, k2s) - k2s * dot(p2, k1s)
    a3 = -nrm + k1s * dot(p3, k2s) - k2s * dot(p3, k1s)
    assert dot(p1, a1) == 0 and dot(p2, a2) == 0 and dot(p3, a3) == 0
    v0 = M_AFF(a1, a2, a3, p2, p3)
    gf = (M_AFF(a1 + p1, a2, a3, p2, p3) - v0 == 0) and (M_AFF(a1, a2 + p2, a3, p2, p3) - v0 == 0) and (M_AFF(a1, a2, a3 + p3, p2, p3) - v0 == 0)
    print("    A ^ F ^ F vertex eps(a1, k2, a2, k3, a3) on the same kind of point: value %s, gauge invariant: %s" % (v0, "PASS" if gf else "FAIL"))
    ok = ok and gf
    print("""
Reading.  (A) the five-dimensional theory has the same trace obstruction as the eleven-dimensional one, with
tr gamma^{[5]} in place of tr Gamma^{[11]}.  (B) the isotropic plane has dimension 2 instead of 5, the
nondegenerate plane L + L* has dimension 4 instead of 10, and there is again exactly one normal direction.
(C) the deformation has a nonvanishing three-point seed on the plane (in D = 11 the characteristic vertex is a
quintic), and the epsilon tensor is saturated only if one polarization points along the normal direction.""")
    print("ALL CHECKS PASSED" if ok else "SOME CHECK FAILED")
