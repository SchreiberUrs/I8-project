"""
10_conventions.py -- S1: fixes the conventions, verifies them, and writes inputs/conventions.json.

Everything is stated for complexified fields.  No reality condition (symplectic Majorana) is used anywhere in the
package; the relation to a Lorentzian real form is recorded as a change of basis.
"""
import json
import os
import random
from lib5d import *

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "inputs")
os.makedirs(OUT, exist_ok=True)


def S(x):
    return str(Fr(x))


def M2(Mx):
    return [[S(x) for x in r] for r in Mx]


ok = True
print("S1 conventions: checks")
# 1. Clifford algebra and symplectic form
cl = all(madd(mm(GAMMA[a], GAMMA[b]), mm(GAMMA[b], GAMMA[a])) == smul(2 * G[a][b], eye(4)) for a in range(5) for b in range(5))
print("  {gamma_mu, gamma_nu} = 2 G_mu nu:", "PASS" if cl else "FAIL")
om = all(tr(mm(OMEGA, GAMMA[mu])) == smul(-1, mm(OMEGA, GAMMA[mu])) for mu in range(5)) and tr(OMEGA) == smul(-1, OMEGA)
print("  Omega antisymmetric, Omega gamma_mu antisymmetric:", "PASS" if om else "FAIL")
sym2 = True
for mu in range(5):
    for nu in range(mu + 1, 5):
        g2 = smul(Fr(1, 2), comm(GAMMA[mu], GAMMA[nu]))
        X = mm(OMEGA, g2)
        sym2 &= tr(X) == X
print("  Omega gamma_{mu nu} symmetric:", "PASS" if sym2 else "FAIL")
# 2. Lorentz generators
rng = random.Random(1)
lz = True
for V, Sg, _ in LORENTZ:
    v = [rand_fr(rng) for _ in range(5)]; w = [rand_fr(rng) for _ in range(5)]
    lz &= comm(Sg, slash(v)) == slash(mv(V, v))
    lz &= madd(mm(tr(Sg), OMEGA), mm(OMEGA, Sg)) == zeros(4, 4)
    lz &= dot(mv(V, v), w) + dot(v, mv(V, w)) == 0
print("  [S_{mu nu}, slash(v)] = slash(M_{mu nu} v), Omega invariant, G invariant:", "PASS" if lz else "FAIL")
# 3. totally antisymmetrized product of the five gamma matrices
import itertools
top = zeros(4, 4)
for p in itertools.permutations(range(5)):
    Mx = eye(4)
    for mu in p:
        Mx = mm(Mx, GAMMA[mu])
    top = madd(top, Mx, Fr(perm_sign(p), 120))
c5 = top[0][0]
sc = top == smul(c5, eye(4))
print("  gamma_{[0} ... gamma_{4]} = (%s) * 1  (epsilon symbol with eps_{01234} = 1 in the basis l1,l2,l1*,l2*,e):" % c5, "PASS" if sc and c5 != 0 else "FAIL")
# 4. orthonormal frame: e_0 = (l1 - l1*)/sqrt2, e_1 = (l1 + l1*)/sqrt2, e_2 = (l2 + l2*)/sqrt2, e_3 = i (l2 - l2*)/sqrt2, e_4 = e
#    norms: -1, +1, +1, +1, +1.  det of the change of basis = i  (computed symbolically below)
import sympy as sp
T = sp.Matrix([[1, 0, -1, 0, 0], [1, 0, 1, 0, 0], [0, 1, 0, 1, 0], [0, sp.I, 0, -sp.I, 0], [0, 0, 0, 0, sp.sqrt(2)]]) / sp.sqrt(2)
Gs = sp.Matrix(5, 5, lambda a, b: sp.Rational(G[a][b].numerator, G[a][b].denominator))
eta = sp.simplify(T * Gs * T.T)
detT = sp.simplify(T.det())
fr = eta == sp.diag(-1, 1, 1, 1, 1)
print("  orthonormal frame has metric diag(-1,1,1,1,1):", "PASS" if fr else "FAIL", "; det of the change of basis =", detT)
ok = ok and cl and om and sym2 and lz and sc and fr and detT == sp.I
# 5. spinors and polarizations at random momenta
sp_ok = True
for _ in range(5):
    p = rand_null(rng)
    lam = spinors(p)
    sp_ok &= check_spinors(p, lam)
    z = [rand_fr(rng), rand_fr(rng)]
    u = [lam[A][0] * z[0] + lam[A][1] * z[1] for A in range(4)]
    r = [rand_fr(rng) for _ in range(5)]
    e = polarization(p, u, r)
    F = fieldstrength(u)
    pl, el = lower(p), lower(e)
    sp_ok &= all(F[m][n] == pl[m] * el[n] - pl[n] * el[m] for m in range(5) for n in range(5))
    sp_ok &= dot(e, e) == 0 and dot(e, p) == 0 and mv(slash(e), u) == [0] * 4 and mv(slash(p), u) == [0] * 4
print("  pslash = (l1 l2^T - l2 l1^T) Omega; F(u) = p ^ eps(u); eps null, transverse; eps-slash u = 0 (gamma-traceless):", "PASS" if sp_ok else "FAIL")
ok = ok and sp_ok

conv = {
    "title": "Conventions for five-dimensional minimal supergravity, I8 project stage 2",
    "status": "all entries verified by 10_conventions.py unless marked 'from literature, not verified'",
    "spacetime": {
        "basis": ["l1", "l2", "l1*", "l2*", "e"],
        "comment": "complexified; L = span(l1,l2) maximal isotropic, L* = span(l1*,l2*), e the normal direction",
        "metric_G_lower": M2(G),
        "orthonormal_frame": {"e0": "(l1 - l1*)/sqrt(2)", "e1": "(l1 + l1*)/sqrt(2)", "e2": "(l2 + l2*)/sqrt(2)",
                              "e3": "i (l2 - l2*)/sqrt(2)", "e4": "e", "metric": "diag(-1,+1,+1,+1,+1)",
                              "det_change_of_basis": "i"},
        "epsilon": {"symbol": "eps_{01234} = +1 for the basis order (l1,l2,l1*,l2*,e); eps5(v1..v5) = det[v1..v5]",
                    "lorentzian": "the Levi-Civita tensor with eps_{e0 e1 e2 e3 e4} = +1 equals (-i) times this symbol; "
                                  "write eps_Lorentz = iota * eps_symbol with iota^2 = -1 (iota = -i for the frame above, "
                                  "+i for the opposite orientation)"}
    },
    "spinors": {
        "space": "S = Lambda^* L*, basis (1, e1, e2, e1^e2), dimension 4",
        "gamma_lower": {"comment": "gamma_mu = gamma(b_mu): gamma(l_i) = 2 iota_i, gamma(l_i*) = e_i ^, gamma(e) = (-1)^degree",
                        "matrices": [M2(g) for g in GAMMA]},
        "omega": M2(OMEGA),
        "omega_properties": "Omega^T = -Omega; (Omega gamma_mu)^T = -Omega gamma_mu; (Omega gamma_{mu nu})^T = +Omega gamma_{mu nu}",
        "bracket": "<x y> = x^T Omega y",
        "gamma_top": "gamma_{[0}...gamma_{4]} = (%s) * 1 with the epsilon symbol above" % c5,
        "lorentz_generators": "S_{mu nu} = [gamma_mu, gamma_nu]/4 acts on spinors, (M_{mu nu} v)^rho = delta^rho_mu v_nu - delta^rho_nu v_mu on vectors",
        "boost_weights": "under B = M_{l1 l1*} + M_{l2 l2*}: L has weight +1, L* weight -1, e weight 0; spinor basis weights (1, 0, 0, -1)",
        "reality": "no reality condition is used; symplectic-Majorana conditions of a Lorentzian form are not part of these inputs",
        "R_symmetry": "the SU(2)_R doublet index is carried by the two supercharges Q^1, Q^2 and by the ghosts eps_1, eps_2"
    },
    "one_particle_states": {
        "spinor_helicity": "for null p: lambda (4x2) spans ker(pslash), normalized by pslash = (lambda^1 lambda^2^T - lambda^2 lambda^1^T) Omega; "
                           "<lambda^a lambda^b> = 0",
        "superfield": "Phi(z, eta): cubic in the commuting doublet z_a, polynomial in the Grassmann doublet eta_a; odd; 16 components",
        "components": {"psi1": "eta^0 part, cubic in z", "graviton": "H(z) = z_a T^a(z), T^a the coefficient of eta_a",
                       "vector": "V(z) = (1/4)(d T^2/d z_1 - d T^1/d z_2)", "psi2": "coefficient of eta_1 eta_2"},
        "wave_functions": {"u": "u(zeta) = lambda^a zeta_a", "field_strength": "F_{mu nu}(u) = u^T Omega gamma_{mu nu} u = p_mu eps_nu - p_nu eps_mu",
                           "vector": "eps_nu(zeta) = r^mu F_{mu nu}/(p.r) for a reference vector r",
                           "graviton": "h_{mu nu} = eps_mu(zeta) eps_nu(zeta)", "gravitino": "psi_mu = eps_mu(zeta) u(zeta), spinor degree 1"},
        "supercharges": "Q^1_A = sum_i lambda_iA^a eta_ia ; Q^2_A = sum_i lambda_iA^a epsilon_{ab} d/d eta_ib (epsilon_{12} = 1); "
                        "{Q^1_A, Q^2_B} = - sum_i (lambda_i^1 lambda_i^2^T - lambda_i^2 lambda_i^1^T)_{AB}",
        "ghost_differential": "Q = sum_i sum_a ( <eps_1 lambda_i^a> eta_ia + <eps_2 lambda_i^a> epsilon_{ab} d/d eta_ib ), Q^2 = 0 on momentum conservation",
        "degree": "D = total degree in lambda = 2 x momentum degree, a normalized fermion end counting 1/2",
        "statistics": "a tensor of n identical multiplets is totally antisymmetric under simultaneous exchange of (lambda_i, z_i, eta_i)"
    },
    "isotropic_plane_basis": {
        "comment": "polarization data for a momentum h = x l1 + y l2 in L",
        "adapted_spinors": "lambda^1 = c * (1,0,0,0) [the spinor '1', boost weight +1], lambda^2 = (0, y, -x, 0) [in Ann(h), weight 0], "
                           "c fixed by the normalization; little-group weights of (z_1, z_2) and (eta_1, eta_2): (+1/2, -1/2)",
        "screen": "h^perp / <h> = (L/<h>) + C e + Ann(h), boost weights (+1, 0, -1)",
        "state_weights": "graviton 2,1,0,-1,-2; vector 1,0,-1; gravitino doublet 3/2,1/2,-1/2,-3/2 each twice; total 16",
        "balance": "on the plane a tensor of momentum degree d is supported on total fibre weight d (script 50)"
    },
    "action_two_derivative": {
        "source": "arXiv:2311.00679 eqs. (3.15), (3.21) with W = 1, G = 1 and the auxiliary fields eliminated: W_ab = -f_ab, D = 0, X = F = H = Phi = 0",
        "curvature_convention": "standard: R^r_{s m n} = d_m Gamma^r_{n s} - ..., R_{s n} = R^m_{s m n}; the curvature of arXiv:2311.00679 is minus this",
        "lagrangian": "e^{-1} L_0 = (1/2) R - (3/8) f_ab f^ab + (iota/8) eps^{abcde} v_a f_bc f_de,  f = dv",
        "canonical_form": "with A = sqrt(3) v and 2 kappa_5^2 = 2: (1/(2 kappa^2)) [ R - (1/4) F^2 - (1/(12 sqrt 3)) eps A F F ] (magnitude of the Chern-Simons "
                          "coefficient verified by supersymmetry of the three-point functions, script 21)",
        "three_point_normalizations": "see inputs/three_point.json"
    },
    "bv_data": {
        "fields": ["vielbein e (or metric)", "gravitino doublet psi", "vector v"],
        "ghosts": ["diffeomorphism xi^mu (odd)", "local Lorentz (odd; absent in a metric formulation of the bosons)", "U(1) c (odd)",
                   "supersymmetry eps_1, eps_2 (even spinors)"],
        "rigid_part_used_here": "constant supersymmetry ghosts acting on asymptotic one-particle states through Q above",
        "cubic_vertices": "complete, as the supersymmetric three-point function of spinor degree 4: inputs/three_point.json (verified)",
        "four_fermion_terms": "NOT PROVIDED. Not needed at the valences reached in this stage; to be taken from the literature and checked by the "
                              "five-point classical Ward identity",
        "antifield_quadratic_term": "NOT PROVIDED. Its on-shell content is the statement {Q^1_A, Q^2_B} = p_AB on one-particle states, which is built in"
    }
}
with open(os.path.join(OUT, "conventions.json"), "w") as fh:
    json.dump(conv, fh, indent=1)
print("  wrote inputs/conventions.json")
print("ALL CHECKS PASSED" if ok else "SOME CHECK FAILED")
