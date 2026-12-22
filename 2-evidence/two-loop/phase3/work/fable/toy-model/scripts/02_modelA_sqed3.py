"""
02_modelA_sqed3.py -- Model A: N=1 supersymmetric QED in three dimensions (one charged scalar
multiplet), two-loop effective potential on the Higgs flat direction, for arbitrary R_xi gauge
parameter xi = a^2, in

   DRED : vector index trace D_s = delta_mu_mu = 3, spin algebra in 3D, loop momenta in d
   CDR  : "naive" continuation, D_s = d  (vector field and Clifford algebra continued to d)

Euclidean Lagrangian (phi = (v + h + i G)/sqrt2, psi = (chi1 + i chi2)/sqrt2, lambda Majorana,
bar(chi) = chi^T C, M = e v):

 L = 1/4 F^2 + |D phi|^2 + bar(psi) gamma.D psi + 1/2 bar(lambda) gamma.d lambda
     + e ( phibar bar(lambda) psi + bar(psi) lambda phi )            [D = d + i e A]
     + 1/(2 xi) (d.A - xi e v G)^2 + cbar( -d^2 + xi e^2 v (v+h) ) c

 cubic :  e A_mu (h d_mu G - G d_mu h) + e^2 v h A^2 - e A_mu bar(chi1) gamma_mu chi2
          + e h bar(lambda) chi1 + e G bar(lambda) chi2 + xi e^2 v h cbar c
 quartic: 1/2 e^2 A^2 (h^2 + G^2)

Spectrum: A (mass M; longitudinal/Goldstone/ghost mass a M), (chi1, lambda) Dirac pair of mass M,
h and chi2 massless (the modulus multiplet).

V_2 = <L_4> - 1/2 int <L_3 L_3>_conn  = V_a + V_b + V_c + V_d + V_e + V_f + V_h   (see REPORT, App. A)

Output: exact reduced expressions (rational in d), pole and finite parts.
"""
import sympy as sp
from engine import (d, x, y, z, Den, I, A, KL, KQ, LQ, reduce_vacuum, expand_eps, eps, mu,
                    sunset_coefficient_sum)

e, M, a = sp.symbols('e M a', positive=True)
Ds = sp.Symbol('D_s')
xi = a ** 2
c = KL


def PT(v):                 # transverse part  (delta - p p/p^2)/(p^2+M^2): scalar factor
    return Den(v, M ** 2)


def PL(v):                 # longitudinal part  xi p p /(p^2 (p^2 + xi M^2)): factor of p_mu p_nu/p^2
    return xi * Den(v, xi * M ** 2)


def diagrams(Ds=Ds):
    D = {}
    # (a)  (e^2 v h A^2)^2 :  -e^2 M^2 int Delta_mn(k) Delta_mn(l) / q^2
    PP = Ds - 2 + c ** 2 * Den(x, 0) * Den(y, 0)
    PLc = 1 - c ** 2 * Den(x, 0) * Den(y, 0)
    LL = c ** 2 * Den(x, 0) * Den(y, 0)
    DD = PT(x) * PT(y) * PP + (PT(x) * PL(y) + PL(x) * PT(y)) * PLc + PL(x) * PL(y) * LL
    D['a: h-A-A sunset'] = -e ** 2 * M ** 2 * DD * Den(z, 0)
    # (b)  (e A (h dG - G dh))^2 : -1/2 e^2 int (k-l).Delta(q).(k-l) /(k^2 (l^2 + xi M^2))
    kmlT = (2 * x + 2 * y - z) - (x - y) ** 2 * Den(z, 0)
    kmlL = (x - y) ** 2 * Den(z, 0)
    D['b: A-h-G sunset'] = -sp.Rational(1, 2) * e ** 2 * (PT(z) * kmlT + PL(z) * kmlL) * Den(x, 0) * Den(y, xi * M ** 2)
    # (c)  (e A chi1 gamma chi2)^2 : -1/2 e^2 int Delta_mn(q) tr[g_m (-i lslash) g_n (i kslash)]/(l^2 (k^2+M^2))
    trT = 2 * ((3 - Ds) * c - 2 * KQ * LQ * Den(z, 0))        # contracted with (delta - q q/q^2)
    trL = 2 * (2 * KQ * LQ * Den(z, 0) - c)                   # contracted with q q/q^2
    D['c: A-chi1-chi2 sunset'] = -sp.Rational(1, 2) * e ** 2 * (PT(z) * trT + PL(z) * trL) * Den(y, 0) * Den(x, M ** 2)
    # (d)  (e h lambda chi1)^2 : + e^2 int (k.l + M^2)/(q^2 (k^2+M^2)(l^2+M^2))
    D['d: h-lambda-chi1 sunset'] = e ** 2 * (c + M ** 2) * Den(z, 0) * Den(x, M ** 2) * Den(y, M ** 2)
    # (e)  (e G lambda chi2)^2 : + e^2 int k.l /((q^2 + xi M^2) l^2 (k^2+M^2))
    D['e: G-lambda-chi2 sunset'] = e ** 2 * c * Den(z, xi * M ** 2) * Den(y, 0) * Den(x, M ** 2)
    # (f)  ghost loop: + 1/2 xi^2 e^2 M^2 int 1/(q^2 (k^2 + xi M^2)(l^2 + xi M^2))
    D['f: h-ghost-ghost sunset'] = sp.Rational(1, 2) * xi ** 2 * e ** 2 * M ** 2 * Den(z, 0) * Den(x, xi * M ** 2) * Den(y, xi * M ** 2)
    # (h)  figure eight: 1/2 e^2 <A_m A_m> ( <h h> + <G G> )
    D['h: figure-eight'] = sp.Rational(1, 2) * e ** 2 * ((Ds - 1) * Den(x, M ** 2) + xi * Den(x, xi * M ** 2)) * (Den(y, 0) + Den(y, xi * M ** 2))
    return D


if __name__ == "__main__":
    print("=" * 100)
    print("Model A: N=1 SQED_3, Higgs flat direction, R_xi gauge with xi = a^2, M = e v")
    print("=" * 100)

    # ---------------- one loop ----------------
    print("\nOne loop:  V_1 = [ (D_s-1)/2 - 1 ] J(M) + [1/2 + 1/2 - 1] J(aM) = (D_s-3)/2 * J(M),")
    print("           J(M) = int_p ln(p^2+M^2) = -M^3/(6 pi) + O(eps)   (no pole in odd dimension)")
    print("   DRED: V_1 = 0 identically.   CDR: V_1 = (d-3)/2 * J(M) -> 0 as eps -> 0.")

    # ---------------- two loops ----------------
    Dg = diagrams()
    red = {}
    print("\nTwo loops: reduced diagrams (exact in d, D_s and a):")
    for name, integrand in Dg.items():
        red[name] = reduce_vacuum(integrand)
        print("\n  [%s]\n     %s" % (name, sp.collect(sp.expand(red[name] / e ** 2), [f for f in red[name].atoms(sp.Function)], sp.factor)), " * e^2")
    total = sum(red.values())
    funcs = sorted(total.atoms(sp.Function), key=sp.default_sort_key)
    total = sp.collect(sp.expand(total), funcs, sp.factor)
    print("\nSum of all diagrams, V_2(D_s) =\n    ", sp.collect(sp.expand(total / e ** 2), funcs, sp.factor), " * e^2")

    # ---------------- literature check of the purely bosonic (scalar QED) part ----------------
    bos = sum(red[k_] for k_ in red if k_[0] in 'abfh').subs(Ds, 3)
    fer = sum(red[k_] for k_ in red if k_[0] in 'cde').subs(Ds, 3)
    sb = sp.simplify(sunset_coefficient_sum(bos)); sf = sp.simplify(sunset_coefficient_sum(fer))
    print("\nCheck against the 3D abelian Higgs model (D_s = 3):")
    print("   sum of sunset coefficients, bosonic diagrams a+b+f+h :", sb, "  fermionic c+d+e :", sf)
    print("   bosonic pole of V_2 = (%s)/(64 pi^2 eps) = -4 e^4 (phibar phi)/(64 pi^2 eps)   [M^2 = e^2 v^2 = 2 e^2 phibar phi]" % sb)
    print("   = + f_2m (phibar phi)/(64 pi^2 eps) with f_2m = -4 e^4: the known two-loop mass counterterm coefficient")
    print("   of the 3D U(1)+Higgs theory at lambda = 0 (hep-lat/9711048 eq. (B.36); hep-lat/9504001 eq. (3)).  ",
          "PASS" if sp.simplify(sb + 2 * e ** 2 * M ** 2) == 0 and sp.simplify(sb + sf) == 0 else "FAIL")

    for scheme, val in (("DRED (D_s = 3)", 3), ("CDR  (D_s = d)", d)):
        t = sp.collect(sp.expand(total.subs(Ds, val)), funcs, sp.factor)
        print("\n" + "-" * 100)
        print(scheme)
        print("   exact reduced V_2 = ", sp.collect(sp.expand(t / e ** 2), funcs, sp.factor), " * e^2")
        print("   sum of sunset coefficients (pole numerator, exact in d):", sunset_coefficient_sum(t))
        pole, fin = expand_eps(t)
        fin = sp.simplify(sp.expand_log(fin, force=True))
        print("   16 pi^2 V_2 = (%s)/eps + (%s) + O(eps)" % (pole, fin))
        fin_v = sp.simplify(fin.subs(M, e * sp.Symbol('v', positive=True)))
        print("              = (%s)  [in terms of v]" % fin_v)

    # ---------------- the 'evanescent x pole' formula ----------------
    print("\n" + "-" * 100)
    U = sp.collect(sp.expand(sp.diff(total, Ds)), funcs, sp.factor)
    print("dV_2/dD_s = U = ", sp.collect(sp.expand(U / e ** 2), funcs, sp.factor), " * e^2   (V_2 is linear in D_s)")
    print("   V_2[CDR] - V_2[DRED] = (d-3) * U ;  only the sunset pole survives eps -> 0:")
    resid = sunset_coefficient_sum(U).subs(d, 3)
    print("   (d-3) U -> (-2 eps) * (%s) /(64 pi^2 eps) = %s" % (resid, sp.simplify(-2 * resid / (64 * sp.pi ** 2))))
    v = sp.Symbol('v', positive=True)
    print("   i.e.  V_2[CDR] = e^4 v^2/(32 pi^2) = e^4 |phi|^2/(16 pi^2),  independent of xi;   V_2[DRED] = 0.")
