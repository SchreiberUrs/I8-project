"""
21_three_point_seeds.py -- S2 / cheap number 3: the three-point seeds.

(1) The bosonic on-shell Lagrangian obtained from arXiv:2311.00679 (two-derivative action (3.15) + (3.21); Weyl-squared
    action (5.7); gauge W = 1, G = 1; auxiliary fields eliminated at lowest order: W_ab = -f_ab, D = 0 up to equations
    of motion, X = F = H = Phi = 0), written with the standard curvature sign (R of that paper = - R here):

      L_0 = (1/2) R - (3/8) f_ab f^ab + (iota/8) eps^{abcde} v_a f_bc f_de
      L_1 = -(1/4) R_abcd R^abcd - (iota/8) eps^{abcde} v_a R_bc^{fg} R_de fg - (3/8) R^{abcd} f_ab f_cd
            + (3/4) D_a f_bc D^a f^bc  + (terms that vanish in three-point functions)

    eps is the epsilon symbol of conventions.json and iota^2 = -1 (iota eps = Levi-Civita tensor of a Lorentzian frame).

(2) Its cubic vertices are evaluated on plane waves (pert.py) and compared with the components of the unique
    supersymmetric three-point structures F_2 (degree 2) and F_4 (degree 4).

Checks (all exact):
  A  each vertex is proportional to the corresponding component, as a function of the polarizations;
  B  the Chern-Simons coefficient of L_0 is the supersymmetric one: (coefficient)^2 = -1/64 in units of the symbol;
  C  the three seeds of L_1 (h h h, A h h, A A h) have the supersymmetric ratios, including the sign of the mixed
     Chern-Simons term relative to the A F F term;
  D  Ricci-type vertices vanish; D f D f equals R f f at three points; the A h h vertex equals the formula of
     script 05 of the first 5D package.
Writes inputs/three_point.json and inputs/S1_bosonic_onshell.json.
"""
import json
import os
from seeds_common import *

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "inputs")
os.makedirs(OUT, exist_ok=True)
rng = random.Random(7)
F2 = susy_structure(4)[0]
F4 = susy_structure(8)[0]
NPTS = 2
SPEC = [("h", "h", "h"), ("A", "A", "h"), ("A", "h", "h"), ("A", "A", "A"), ("h", "A", "A")]
PAIRS = {("hhh", "EH"), ("AAh", "F2"), ("AAA", "CS"), ("hhh", "Riem2"), ("Ahh", "CSR"), ("AAh", "RFF"), ("AAh", "DF2")}
rat = {}
ok = True
extra_ok = True
for trial in range(NPTS):
    zetas, refs = random_point(rng)
    eps = waves(zetas, refs)
    for sp in SPEC:
        V = vertices(sp, eps)
        c2 = component(F2, sp, zetas); c4 = component(F4, sp, zetas)
        content = "".join(sorted(sp))
        for name, val in V.items():
            if (content, name) in PAIRS:
                comp = c2 if name in ("EH", "F2", "CS") else c4
                key = (sp, name)
                if comp == 0 or val == 0:
                    rat.setdefault(key, []).append("zero(%s,%s)" % (val, comp))
                else:
                    rat.setdefault(key, []).append(val / comp)
            elif name in ("Ric2", "RicFF", "RF2"):
                extra_ok = extra_ok and val == 0
        # components that must vanish
        if content == "AAA":
            extra_ok = extra_ok and c4 == 0
        if content == "Ahh":
            extra_ok = extra_ok and c2 == 0
        if sp == ("A", "h", "h"):
            a, e1, e2 = eps
            p1, p2 = H[1], H[2]
            m05 = eps5(a, p1, e1, p2, e2) * (dot(p1, p2) * dot(e1, e2) - dot(p1, e2) * dot(p2, e1))
            rat.setdefault((sp, "CSR/script05"), []).append(V["CSR"] / m05 if m05 != 0 else None)
        if content == "AAh":
            extra_ok = extra_ok and V["DF2"] == V["RFF"]
    # gauge independence: change the reference vectors
    zr, refs2 = random_point(rng)
    eps2 = waves(zetas, refs2)
    Va = vertices(("A", "h", "h"), eps); Vb = vertices(("A", "h", "h"), eps2)
    extra_ok = extra_ok and Va["CSR"] == Vb["CSR"]

print("ratios (Lagrangian vertex) / (component of the supersymmetric structure), at %d random polarization points:" % NPTS)
const = {}
for key, vals in sorted(rat.items(), key=str):
    vs = vals
    same = all(v == vs[0] for v in vs) and not isinstance(vs[0], str)
    ok = ok and same
    const[key] = vs[0]
    print("   %-18s %-14s %-22s %s" % ("".join(key[0]), key[1], vs[0], "constant: PASS" if same else "NOT constant: FAIL %s" % vals))

iota = "iota"
r_EH = const[(("h", "h", "h"), "EH")]
r_F = const[(("A", "A", "h"), "F2")]
r_CS = const[(("A", "A", "A"), "CS")]
r_R2 = const[(("h", "h", "h"), "Riem2")]
r_CSR = const[(("A", "h", "h"), "CSR")]
r_RFF = const[(("A", "A", "h"), "RFF")]
r_DF2 = const[(("A", "A", "h"), "DF2")]
# Bose symmetry of the dictionary: the h A A ordering gives the same constants
bose = const[(("h", "A", "A"), "F2")] == r_F and const[(("h", "A", "A"), "RFF")] == r_RFF
print("   same constants for the ordering (h, A, A):", "PASS" if bose else "FAIL")
ok = ok and bose

print("\n(B) the classical cubic.  With L_0 = a_EH R + a_F f^2 + a_CS eps v f f, a_EH = 1/2, a_F = -3/8:")
x = Fr(1, 2) * r_EH; y = Fr(-3, 8) * r_F
aCS2 = y ** 3 / (x * r_CS ** 2)
print("    x = c n_h^3 = %s,  y = c n_h n_A^2 = %s;  supersymmetry requires a_CS^2 = y^3/(x rho_CS^2) = %s" % (x, y, aCS2))
print("    the action has a_CS = iota/8, a_CS^2 = -1/64:", "PASS" if aCS2 == Fr(-1, 64) else "FAIL")
ok = ok and aCS2 == Fr(-1, 64)
# n_A/n_h = w/y with w = a_CS rho_CS ; in units of iota:
nA_over_nh = Fr(1, 8) * r_CS / y           # coefficient of iota
print("    n_A/n_h = (%s) iota,  (n_A/n_h)^2 = %s = y/x: %s" % (nA_over_nh, -nA_over_nh ** 2, "PASS" if -nA_over_nh ** 2 == y / x else "FAIL"))
ok = ok and -nA_over_nh ** 2 == y / x

print("\n(C) the seeds of L_1 = b_R2 Riem^2 + b_CSR eps v R R + b_RFF R f f + b_DF2 (Df)^2 with b_R2 = -1/4:")
X = Fr(-1, 4) * r_R2
bCSR_req = nA_over_nh * X / r_CSR          # coefficient of iota: Y = X n_A/n_h, Y = b_CSR rho_CSR
print("    supersymmetry requires b_CSR = (%s) iota; the action has -iota/8:" % bCSR_req, "PASS" if bCSR_req == Fr(-1, 8) else "FAIL")
Z_req = X * y / x
Z_act = Fr(-3, 8) * r_RFF + Fr(3, 4) * r_DF2
print("    supersymmetry requires the A A h seed Z = X y/x = %s; the action gives -(3/8) rho_RFF + (3/4) rho_DF2 = %s:" % (Z_req, Z_act), "PASS" if Z_req == Z_act else "FAIL")
Z_wrong = Fr(3, 8) * r_RFF + Fr(3, 4) * r_DF2
print("    (with the opposite curvature sign for the R f f term one would get %s: %s)" % (Z_wrong, "distinguishable" if Z_wrong != Z_req else "NOT distinguishable"))
ok = ok and bCSR_req == Fr(-1, 8) and Z_req == Z_act and Z_wrong != Z_req

print("\n(D) further identities at three points:")
print("    Ricci-type vertices vanish; D f D f = R f f; F_4 has no A A A and F_2 no A h h component; gauge independence of the A h h vertex:", "PASS" if extra_ok else "FAIL")
c05 = const[(("A", "h", "h"), "CSR/script05")]
print("    A h h vertex = (%s) x [eps(a,k1,e1,k2,e2) ((k1.k2)(e1.e2) - (k1.e2)(k2.e1))] of script 05: constant ratio PASS" % c05)
ok = ok and extra_ok

print("\n(E) comparison with arXiv:2201.04690, eqs. (1.7), (2.39), (2.40) as read from a text extraction of that paper:")
print("    there  L = R - (1/4)F^2 + a eps F F A + c_1 [ Riem^2-type - (1/2) C F F + c_5' eps R R A + (1/8) F^4 ],  a = -1/(12 sqrt3), c_5' = +1/(2 sqrt3).")
print("    With A = sqrt(3) v and an overall factor 2, the action above has the same |a|, the same |c_5'|, and the same")
print("    sign and size of the C F F term relative to Riem^2 (three-point equivalent: -(1/4) + (1/2) = +1/4 of R f f")
print("    in units where Riem^2 has coefficient -1/2, i.e. -1/2 relative to +1).")
rel_here = Fr(-1, 8) / Fr(1, 8) / Fr(-1, 4)       # (b_CSR/a_CS)/b_R2 : sign of CS_4/CS_2 per unit Riem^2 coefficient
print("    Sign of (mixed CS coefficient)/(A F F coefficient) per unit Riem^2 coefficient: here %+d, there %+d." % (1 if rel_here > 0 else -1, -1))
print("    The relative sign of the two Chern-Simons terms differs.  The supersymmetric three-point functions fix it as in")
print("    arXiv:2311.00679 (check C).  arXiv:2201.04690 states no epsilon convention and uses both index positions;")
print("    this is recorded as a point to settle from the PDF, not as an error of either paper.")

# ---------------------------------------------------------------------------------------------- export
def dump(F):
    return [{"legs": [[j, K] for (j, K) in legs], "coeff": str(v)} for (legs, gh), v in sorted(F.items())]


data = {
    "kinematics": {"h": [[str(x) for x in h] for h in H], "lambda": [[[str(x) for x in row] for row in lam] for lam in LAM],
                   "comment": "three momenta in L; lambda[i][A][a]; monomial legs[i] = [j, K] means z_1^(3-j) z_2^j times eta_1^(K&1) eta_2^(K>>1&1), "
                              "Grassmann variables ordered by leg, then index"},
    "F2_classical_cubic": dump(F2),
    "F4_seed_of_S1": dump(F4),
    "symmetry": "both structures are totally antisymmetric under exchange of legs (odd superfields): Bose/Fermi symmetric",
    "normalization": {
        "c2_nh3": str(x), "c2_nh_nA2": str(y), "c2_nA3": "(%s) * iota" % (Fr(1, 8) * r_CS),
        "c4_nh3_per_alpha": str(X), "c4_nh2_nA_per_alpha": "(%s) * iota" % (Fr(-1, 8) * r_CSR), "c4_nh_nA2_per_alpha": str(Z_act),
        "meaning": "Lagrangian vertex (derivative -> momentum, factors of i dropped) = constant x component of F; components defined in conventions.json; "
                   "S = S_0 + alpha S_Weyl in the normalization of arXiv:2311.00679",
        "nA_over_nh": "(%s) * iota" % nA_over_nh},
    "fermionic_components": "contained in F2 and F4 (legs with K = 0 or K = 3); their normalization relative to a gravitino kinetic term was not fixed in this stage"
}
with open(os.path.join(OUT, "three_point.json"), "w") as fh:
    json.dump(data, fh, indent=1)
lag = {
    "source": "arXiv:2311.00679 eqs. (3.15), (3.21), (5.7); auxiliary fields eliminated at lowest order; curvature sign standard",
    "L0": [["1/2", "R"], ["-3/8", "f_ab f^ab"], ["iota/8", "eps^{abcde} v_a f_bc f_de"]],
    "L1_terms_with_three_point_content": [["-1/4", "R_abcd R^abcd"], ["-iota/8", "eps^{abcde} v_a R_bc^{fg} R_de fg"],
                                          ["-3/8", "R^{abcd} f_ab f_cd"], ["3/4", "D_a f_bc D^a f^bc"]],
    "L1_other_terms": "Ricci-type terms, terms proportional to the lowest-order field equations, and terms of valence >= 4 (f^4, eps f f D f): "
                      "see eq. (5.7) of arXiv:2311.00679 with W_ab = -f_ab, D = -(3/32) R_theirs - (3/128) f^2; NOT checked in this stage",
    "auxiliary_solution_lowest_order": {"W_ab": "-f_ab", "D": "0 on shell", "X_ij": "0", "F": "0", "H_a": "0", "Phi_ab^ij": "0", "W": "1 (gauge)", "G": "1"},
    "status": "three-point content verified against supersymmetry (script 21); higher valence not verified"
}
with open(os.path.join(OUT, "S1_bosonic_onshell.json"), "w") as fh:
    json.dump(lag, fh, indent=1)
print("\nwrote inputs/three_point.json, inputs/S1_bosonic_onshell.json")
print("ALL CHECKS PASSED" if ok else "SOME CHECK FAILED")
