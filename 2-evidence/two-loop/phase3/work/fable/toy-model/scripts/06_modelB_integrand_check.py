"""
06_modelB_integrand_check.py -- independent check of the Model B propagators and integrands (DRED, n = 3).

 (1) the gauge propagator is the exact inverse of the kinetic kernel
        K_mn(p) = kappa eps_{mns} p_s + kappa M delta_mn + (kappa/(zeta M)) p_m p_n ;
 (2) the fermion propagators are the exact inverse of [[i pslash, v],[v, sigma kappa]]  (v^2 = kappa M);
 (3) the seven two-loop integrands of 05_modelB_csmatter.py agree with a brute-force evaluation using
     Pauli matrices (sigma_a sigma_b = delta_ab + i eps_abc sigma_c, hence tr(sigma_a sigma_b sigma_c) = 2 i eps_abc),
     the explicit Levi-Civita tensor and explicit index sums, for random rational momenta;
 (4) the modulino self-energy integrand at zero momentum, likewise.
All arithmetic exact.
"""
import random
import sympy as sp
from sympy import Rational as R, I as im, eye, zeros, Matrix, LeviCivita
from engine import x, y, z, Den
import importlib
modB = importlib.import_module("05_modelB_csmatter")

g = [Matrix([[0, 1], [1, 0]]), Matrix([[0, -im], [im, 0]]), Matrix([[1, 0], [0, -1]])]
n = 3
kap_, M_, b_ = R(2), R(8), R(3, 2)      # kappa, M, b  (zeta = b^2); v^2 = kappa M = 16
v_ = sp.sqrt(kap_ * M_)
zeta_ = b_ ** 2
dot = lambda u, w: sum(u[i] * w[i] for i in range(n))
sl = lambda p: sum((p[i] * g[i] for i in range(n)), zeros(2))
tr = lambda m_: m_.trace()
random.seed(7)

for a in range(3):
    for b in range(3):
        assert g[a] * g[b] == (1 if a == b else 0) * eye(2) + im * sum((LeviCivita(a, b, c_) * g[c_] for c_ in range(3)), zeros(2))


def Delta(p):
    p2 = dot(p, p)
    return Matrix(n, n, lambda i, j: (M_ / kap_) * ((1 if i == j else 0) - p[i] * p[j] / p2) / (p2 + M_ ** 2)
                  - (1 / kap_) * sum(LeviCivita(i, j, s) * p[s] for s in range(n)) / (p2 + M_ ** 2)
                  + (zeta_ * M_ / kap_) * p[i] * p[j] / (p2 * (p2 + zeta_ * M_ ** 2)))


def Kgauge(p):
    xi_ = zeta_ * M_ / kap_
    return Matrix(n, n, lambda i, j: kap_ * sum(LeviCivita(i, j, s) * p[s] for s in range(n))
                  + kap_ * M_ * (1 if i == j else 0) + p[i] * p[j] / xi_)


ok = True
for sigma in (+1, -1):
    for trial in range(3):
        k = [R(random.randint(-9, 9), random.randint(1, 5)) for _ in range(n)]
        l = [R(random.randint(-9, 9), random.randint(1, 5)) for _ in range(n)]
        q = [-(k[i] + l[i]) for i in range(n)]
        X, Y, Z = dot(k, k), dot(l, l), dot(q, q)
        # (1) gauge propagator
        assert sp.simplify(Kgauge(k) * Delta(k) - eye(3)) == zeros(3)
        # (2) fermion propagators: block matrix on (chi1, lambda)
        def S(p):
            p2 = dot(p, p)
            Sxx = (-im * sl(p) - sigma * M_ * eye(2)) / (p2 + M_ ** 2)
            Sxl = (v_ / kap_) * (im * sigma * sl(p) + M_ * eye(2)) / (p2 + M_ ** 2)
            Sll = (sigma * p2 * eye(2) - im * M_ * sl(p)) / (kap_ * (p2 + M_ ** 2))
            return Sxx, Sxl, Sll
        Sxx, Sxl, Sll = S(k)
        KF = Matrix(sp.BlockMatrix([[im * sl(k), v_ * eye(2)], [v_ * eye(2), sigma * kap_ * eye(2)]]))
        SF = Matrix(sp.BlockMatrix([[Sxx, Sxl], [Sxl, Sll]]))
        assert sp.simplify(KF * SF - eye(4)) == zeros(4)
        # (3) integrands
        Dk, Dl, Dq = Delta(k), Delta(l), Delta(q)
        brute = {}
        brute['a: h-A-A sunset'] = -kap_ * M_ * sum(Dk[i, j] * Dl[i, j] for i in range(n) for j in range(n)) / Z
        kml = [k[i] - l[i] for i in range(n)]
        brute['b: A-h-G sunset'] = -R(1, 2) * sum(kml[i] * Dq[i, j] * kml[j] for i in range(n) for j in range(n)) / (X * (Y + zeta_ * M_ ** 2))
        S2_l = -im * sl(l) / Y
        mk = [-ki for ki in k]
        Sxx_mk, Sxl_mk, Sll_mk = S(mk)
        Sxx_l, Sxl_l, Sll_l = S(l)
        brute['c: A-chi1-chi2 sunset'] = -R(1, 2) * sum(Dq[i, j] * tr(g[i] * S2_l * g[j] * Sxx_mk) for i in range(n) for j in range(n))
        brute['d: h-lambda-chi1 sunset'] = R(1, 2) * (tr(Sxx_l * Sll_mk) + tr(Sxl_l * Sxl_mk)) / Z
        brute['e: G-lambda-chi2 sunset'] = R(1, 2) * tr(S2_l * Sll_mk) / (Z + zeta_ * M_ ** 2)
        brute['f: h-ghost-ghost sunset'] = R(1, 2) * zeta_ ** 2 * (M_ ** 3 / kap_) / (Z * (X + zeta_ * M_ ** 2) * (Y + zeta_ * M_ ** 2))
        trD = lambda p2: 2 * (M_ / kap_) / (p2 + M_ ** 2) + (zeta_ * M_ / kap_) / (p2 + zeta_ * M_ ** 2)
        brute['h: figure-eight'] = R(1, 2) * trD(X) * (1 / Y + 1 / (Y + zeta_ * M_ ** 2))
        Dg = modB.diagrams()
        tot_struct, tot_brute = 0, 0
        for name, expr in Dg.items():
            val = expr.subs(modB.SCHEMES['DRED']).subs({modB.sig: sigma, modB.M: M_, modB.kap: kap_, modB.b_: b_})
            val = val.replace(Den, lambda v, msq: 1 / (v + msq)).subs({x: X, y: Y, z: Z})
            # (d) is symmetrised differently in the two forms only after integration (k <-> l); compare the
            # k<->l symmetrised integrand for (d), exact equality for the others.
            if name.startswith('d'):
                Sxx_ml, Sxl_ml, Sll_ml = S([-li for li in l])
                Sxx_k, Sxl_k, Sll_k = S(k)
                br2 = R(1, 2) * (tr(Sxx_k * Sll_ml) + tr(Sxl_k * Sxl_ml)) / Z
                val2 = expr.subs(modB.SCHEMES['DRED']).subs({modB.sig: sigma, modB.M: M_, modB.kap: kap_, modB.b_: b_})
                val2 = val2.replace(Den, lambda v, msq: 1 / (v + msq)).subs({x: Y, y: X, z: Z}, simultaneous=True)
                diff = sp.simplify((val + val2) - (brute[name] + br2))
            else:
                diff = sp.simplify(val - brute[name])
            if diff != 0:
                ok = False
                print("MISMATCH", sigma, name, sp.nsimplify(val), sp.nsimplify(brute[name]))
        # (4) modulino self-energy integrand at zero momentum: g_n S_chi1(p) g_m Delta_mn(p) - S_lambda(p) G(p)
        p = k
        Sxx_p, Sxl_p, Sll_p = S(p)
        Dp = Delta(p)
        sig_mat = sum((g[j] * Sxx_p * g[i] * Dp[i, j] for i in range(n) for j in range(n)), zeros(2)) - Sll_p / (X + zeta_ * M_ ** 2)
        MA2 = M_ ** 2
        aT = (M_ / kap_) / (X + MA2); bO = -(1 / kap_) / (X + MA2); cL = (zeta_ * M_ / kap_) / (X + zeta_ * M_ ** 2)
        scalar = (1 / (X + M_ ** 2)) * (-sigma * M_ * (2 * aT + cL) + 2 * X * bO) - (sigma * X / kap_) / ((X + M_ ** 2) * (X + zeta_ * M_ ** 2))
        # the brute-force matrix = scalar * 1 + (terms linear in pslash, which integrate to zero)
        resid = sp.simplify(sig_mat - scalar * eye(2))
        lin = sp.simplify(resid - (tr(resid * sl(p)) / (2 * X)) * sl(p))
        if lin != zeros(2):
            ok = False
            print("MISMATCH modulino self-energy", sigma)

print("gauge propagator = K^{-1}: checked;  fermion propagators = K_F^{-1}: checked")
print("7 two-loop integrands and the modulino self-energy integrand vs brute force (Pauli matrices, explicit eps): "
      + ("all agree exactly" if ok else "MISMATCH"))
print("PASS" if ok else "FAIL")
