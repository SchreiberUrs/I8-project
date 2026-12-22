"""
05_modelB_csmatter.py -- Model B: N=1 supersymmetric abelian Chern-Simons-matter theory in three
dimensions with vanishing superpotential (marginal couplings only; kappa dimensionless), two-loop
effective potential on the flat direction, in an R_xi-type gauge with longitudinal mass^2 = zeta M^2.

Euclidean Lagrangian (matter part as in Model A with e = 1; lambda is auxiliary):

 L = (i kappa/2) eps_{mnr} A_m d_n A_r + (sigma kappa/2) bar(lambda) lambda
     + |D phi|^2 + bar(psi) gamma.D psi + ( phibar bar(lambda) psi + bar(psi) lambda phi ) + gauge fixing

 sigma = +-1 is the sign of the gaugino mass term relative to the Chern-Simons term; N=1 supersymmetry
 fixes it.  It is NOT put in by hand below: both signs are computed and the supersymmetric one is
 identified by the vanishing of the nonlocal (logarithmic) part of V_2.

Background phi = v/sqrt2:  M = v^2/kappa is the mass of the vector multiplet
 (A: one massive polarisation; (chi1, lambda): one Majorana fermion of mass sigma M);
 h, chi2 massless.

Propagators (see REPORT App. B):
  <A_m A_n>(p)   = (M/kappa) (delta_mn - p_m p_n/p^2)/(p^2+M^2) - (1/kappa) eps_{mns} p_s/(p^2+M^2)
                   + (zeta M/kappa) p_m p_n/(p^2 (p^2 + zeta M^2))
  <chi1 chi1bar> = (-i pslash - sigma M)/(p^2+M^2)
  <chi1 lambdabar> = (v/kappa)(i sigma pslash + M)/(p^2+M^2)
  <lambda lambdabar> = (sigma p^2 - i M pslash)/(kappa (p^2+M^2))

Prescriptions for the vector/epsilon algebra, encoded by three numbers
  D_s : delta_mu_mu
  e2  : eps_{mns} eps_{mnt} = e2 delta_st
  e1  : (eps.p)^2 = - e1 p^2 (delta - pp/p^2)       [enters the inversion of the kinetic operator]
are
  DRED          : D_s = 3, e2 = 2, e1 = 1                      (algebra in 3D, momenta in d)
  N1 "delta"    : D_s = d, e2 = 2, e1 = 1                      (only the Kronecker trace continued)
  N2 "det"      : D_s = d, e2 = (d-1)(d-2), e1 = d-2           (eps eps = determinant of d-dim deltas)
  CYC "cyclic"  : odd Clifford traces set to zero (the consistent cyclic continuation)
"""
import sympy as sp
from engine import (d, x, y, z, Den, I, A, KL, KQ, LQ, reduce_vacuum, expand_eps, eps, mu,
                    sunset_coefficient_sum, reduce_oneloop, oneloop_value_d3)

M, kap, b_ = sp.symbols('M kappa b', positive=True)     # zeta = b^2
sig = sp.Symbol('sigma')
Ds, e1, e2, todd = sp.symbols('D_s e1 e2 t_odd')         # t_odd = 1: keep tr(g g g) = 2 i eps ; 0: cyclic
zeta = b_ ** 2
c = KL


def diagrams():
    MA2 = M ** 2 / e1                        # pole of the vector propagator: p^2 = -M^2/e1
    aT = lambda v: (M / (e1 * kap)) * Den(v, MA2)             # coefficient of (delta - pp/p^2)
    bO = lambda v: -(1 / (e1 * kap)) * Den(v, MA2)            # coefficient of eps_{mns} p_s
    cL = lambda v: (zeta * M / kap) * Den(v, zeta * M ** 2)   # coefficient of p p/p^2
    D = {}
    PP = Ds - 2 + c ** 2 * Den(x, 0) * Den(y, 0)
    PLc = 1 - c ** 2 * Den(x, 0) * Den(y, 0)
    LL = c ** 2 * Den(x, 0) * Den(y, 0)
    DD = aT(x) * aT(y) * PP + (aT(x) * cL(y) + cL(x) * aT(y)) * PLc + cL(x) * cL(y) * LL \
         + bO(x) * bO(y) * e2 * c
    D['a: h-A-A sunset'] = -kap * M * DD * Den(z, 0)
    kmlT = (2 * x + 2 * y - z) - (x - y) ** 2 * Den(z, 0)
    kmlL = (x - y) ** 2 * Den(z, 0)
    D['b: A-h-G sunset'] = -sp.Rational(1, 2) * (aT(z) * kmlT + cL(z) * kmlL) * Den(x, 0) * Den(y, zeta * M ** 2)
    trT = 2 * ((3 - Ds) * c - 2 * KQ * LQ * Den(z, 0))
    trL = 2 * (2 * KQ * LQ * Den(z, 0) - c)
    trO = todd * 2 * sig * M * e2 * LQ          # tr[g_m (-i lslash) g_n (-sigma M)] eps_{mns} q_s
    D['c: A-chi1-chi2 sunset'] = -sp.Rational(1, 2) * (aT(z) * trT + cL(z) * trL + bO(z) * trO) * Den(y, 0) * Den(x, M ** 2)
    D['d: h-lambda-chi1 sunset'] = (M / kap) * (2 * c - x + M ** 2) * Den(z, 0) * Den(x, M ** 2) * Den(y, M ** 2)
    D['e: G-lambda-chi2 sunset'] = (M / kap) * c * Den(z, zeta * M ** 2) * Den(y, 0) * Den(x, M ** 2)
    D['f: h-ghost-ghost sunset'] = sp.Rational(1, 2) * zeta ** 2 * (M ** 3 / kap) * Den(z, 0) * Den(x, zeta * M ** 2) * Den(y, zeta * M ** 2)
    D['h: figure-eight'] = sp.Rational(1, 2) * ((Ds - 1) * aT(x) + cL(x)) * (Den(y, 0) + Den(y, zeta * M ** 2))
    return D


SCHEMES = {
    'DRED': {Ds: 3, e2: 2, e1: 1, todd: 1},
    'N1 (delta trace continued)': {Ds: d, e2: 2, e1: 1, todd: 1},
    'N2 (det rule)': {Ds: d, e2: (d - 1) * (d - 2), e1: d - 2, todd: 1},
    'CYC (odd traces dropped)': {Ds: 3, e2: 2, e1: 1, todd: 0},
}


def total(scheme, sigma):
    Dg = diagrams()
    tot = 0
    for name, integrand in Dg.items():
        integrand = integrand.subs(SCHEMES[scheme]).subs(sig, sigma)
        tot += reduce_vacuum(integrand)
    return tot


def pretty(expr, unit):
    funcs = sorted(expr.atoms(sp.Function), key=sp.default_sort_key)
    return sp.collect(sp.expand(expr / unit), funcs, sp.factor)



def modulino_mass(scheme, sigma=None):
    """one-loop self-energy of the massless fermion chi2 at zero momentum (coefficient of 1/2 chibar2 chi2):
         Sigma(0) = int_p g_n S_chi1(p) g_m Delta_mn(p)  -  int_p S_lambda(p) G(p)
       Only the Lorentz-scalar part survives.  The eps-odd term uses g_n pslash g_m eps_{mns} p_s = i e2 p^2,
       which is the odd Clifford trace (factor t_odd)."""
    MA2 = M ** 2 / e1
    aT = (M / (e1 * kap)) * Den(x, MA2)
    bO = -(1 / (e1 * kap)) * Den(x, MA2)
    cL = (zeta * M / kap) * Den(x, zeta * M ** 2)
    sig_c = Den(x, M ** 2) * (-sig * M * ((Ds - 1) * aT + cL) + todd * e2 * x * bO)
    sig_e = -(sig * x / kap) * Den(x, M ** 2) * Den(x, zeta * M ** 2)
    expr = (sig_c + sig_e).subs(SCHEMES[scheme])
    if sigma is not None:
        expr = expr.subs(sig, sigma)
    return reduce_oneloop(expr)


if __name__ == "__main__":
    unit = M / kap
    print("=" * 100)
    print("Model B: N=1 abelian Chern-Simons-matter, W = 0, flat direction, M = v^2/kappa, zeta = b^2")
    print("=" * 100)
    print("\nOne loop (DRED): V_1 = 1/2 J(M) [A] + 1/2 J(bM) [A long.] + 1/2 J(bM) [G] - J(bM) [ghost] - 1/2 J(M) [chi1,lambda] = 0")

    print("\n--- DRED, per diagram, general sigma (sigma^2 = 1 used) ---")
    Dg = diagrams()
    tot = 0
    for name, integrand in Dg.items():
        r = reduce_vacuum(integrand.subs(SCHEMES['DRED']))
        r = sp.expand(r).subs(sig ** 2, 1)
        tot += r
        print("  [%s]  %s  * M/kappa" % (name, pretty(r, unit)))
    tot = sp.expand(tot)
    print("\n  V_2[DRED](sigma) = ", pretty(tot, unit), " * M/kappa     (exact in d: every sunset master cancels)")

    print("\n--- one-loop mass of the modulino chi2 (finite one-loop datum; fixes the one-loop superpotential) ---")
    for scheme in SCHEMES:
        mm = modulino_mass(scheme)
        val = sp.simplify(oneloop_value_d3(mm).subs(sig ** 2, 1))
        print("  %-28s m_chi = %s   ->   %s at d=3" % (scheme, sp.collect(sp.expand(mm), [f for f in mm.atoms(sp.Function)], sp.factor), sp.factor(val)))
    print("  => in DRED (and N1, N2 as eps->0): m_chi = 3M/(4 pi kappa) for either sigma and any gauge parameter;")
    print("     W_1 = w (Phibar Phi)^2/kappa^2 with W_1'' = 3 w M/kappa = m_chi  =>  w = 1/(4 pi).")
    print("     In the cyclic continuation (odd traces dropped) m_chi = 0: the one-loop data are NOT matched.")

    print("\n--- two-loop Ward identity on the flat direction:  V_2 = (1/2) (W_1')^2 = m_chi^2 kappa M/18 ---")
    results = {}
    for scheme in SCHEMES:
        for s in (-1, +1):
            t = total(scheme, s)
            pole, fin = expand_eps(t)
            fin = sp.simplify(sp.expand_log(sp.simplify(fin), force=True))
            mm = sp.simplify(oneloop_value_d3(modulino_mass(scheme, s)))
            rhs = sp.simplify(mm ** 2 * kap * M / 18 * 16 * sp.pi ** 2)
            results[(scheme, s)] = (pole, fin, rhs)
            print("  %-28s sigma=%+d : 16pi^2 V_2 = (%s)/eps + (%s) ;  16pi^2 (1/2)(W_1')^2 = %s ;  defect = %s"
                  % (scheme, s, sp.simplify(pole), fin, rhs, sp.simplify(fin - rhs)))
            if scheme not in ('DRED',) and s == -1:
                print("  %-28s            sunset-coefficient sum (exact in d): %s" % ("", sp.factor(sunset_coefficient_sum(t))))
    print("""
Reading of the table
  * DRED, sigma = -1: defect = 0.  The two-loop Ward identity holds, with a NONZERO one-loop self-bracket term
    (1/2)(W_1')^2 = M^3/(32 pi^2 kappa) = v^6/(32 pi^2 kappa^4).   sigma = +1 gives V_2 < 0: not supersymmetric.
  * N1, N2 (continued Kronecker trace / determinant rule), sigma = -1: one-loop data matched, pole and logarithm
    cancel, defect = finite rational multiple of M^3/kappa: 'evanescent numerator x overall two-loop pole'.
    Removable by the finite local counterterm  - defect * |phi|^6-type term;  N1 and N2 differ from each other.
  * CYC: m_chi = 0, one-loop data not matched: inadmissible (toy analogue of the unprojected prescription).""")
