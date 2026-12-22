"""FOLLOWUP-001: the phase of the couplings against the holomorphic trace in the physical weight.

Rule under test (three statements):
 (i)   physical weight exp(i S_L/hbar), S_L the real action, Feynman contour;
 (ii)  the holomorphic trace int(.) ^ d^5z on the Euclidean slice is the analytic continuation of +-(real Lorentzian
       volume form): the frame change (t_L, x_j, y_j) -> (t = i t_L, b_j, z_j) has determinant i^(d+1), real for d odd;
 (iii) hence against int(.) ^ d^5z every coupling c_j of S_L enters the formal weight as +-(i/hbar) c_j:
       hbar_formal = -+ i hbar, hbar_formal^2 = -hbar^2 at two loops.
Checks on solved physical cases, each also evaluated with the chain's rule (real hbar against the same trace).
"""
import json, sympy as sp, mpmath as mp, numpy as np
out = {}

# ------------------------------------------------------------------ (ii) the determinant
def frame_det(d):
    n = 2 * d + 1
    M = np.zeros((n, n), dtype=complex)          # rows: new coordinates (t, b_1, z_1, ..., b_d, z_d) in terms of (t_L, x_1, y_1, ...)
    M[0, 0] = 1j                                 # t = i t_L  (so that dt^2 = -dt_L^2)
    for j in range(d):
        M[1 + 2 * j, 1 + 2 * j] = 1 / np.sqrt(2); M[1 + 2 * j, 2 + 2 * j] = -1j / np.sqrt(2)   # b = (x - i y)/sqrt2
        M[2 + 2 * j, 1 + 2 * j] = 1 / np.sqrt(2); M[2 + 2 * j, 2 + 2 * j] = 1j / np.sqrt(2)    # z = (x + i y)/sqrt2
    return np.linalg.det(M)
for d in (0, 1, 2, 3, 5):
    v = frame_det(d)
    print(f"(ii) d = {d}: dt ^ prod(db ^ dz) = ({v.real:+.3f}{v.imag:+.3f}i) dt_L ^ prod(dx ^ dy)   [i^(d+1)]")
    out[f"frame_det_d={d}"] = [round(v.real, 12), round(v.imag, 12)]
# per complex direction: db ^ dz = i dx ^ dy
d2 = np.linalg.det(np.array([[1, -1j], [1, 1j]]) / np.sqrt(2))
print("     per complex direction: db ^ dz = (%+.0f%+.0fi) dx ^ dy ; holomorphic trace = i^d x Euclidean Lebesgue measure" % (d2.real, d2.imag))
out["db^dz / dx^dy"] = [round(d2.real, 12), round(d2.imag, 12)]

# ------------------------------------------------------------------ P0: metric-type term, d = 0, two loops
# H = p^2/2 + w^2 q^2/2 + lam q^3.  Known: second-order Rayleigh-Schroedinger shift of the ground state.
hb, w, lam = sp.symbols("hbar omega lambda", positive=True)
a = sp.sqrt(hb / (2 * w))                        # q = a (A + A^dagger)
# <n| q^3 |0> : n = 1 -> 3 a^3 ; n = 3 -> sqrt(6) a^3
RS = -lam ** 2 * ((3 * a ** 3) ** 2 / (hb * w) + (sp.sqrt(6) * a ** 3) ** 2 / (3 * hb * w))
tau = sp.symbols("tau", real=True)
G = hb * sp.exp(-w * sp.Abs(tau)) / (2 * w)       # formal rule: -hbar / K(i w_E), K(w0) = w0^2 - w^2  ->  hbar/(w_E^2 + w^2)
theta = sp.integrate((hb * sp.exp(-w * tau) / (2 * w)) ** 3, (tau, 0, sp.oo)) * 2
dumb = (hb / (2 * w)) ** 2 * sp.integrate(hb * sp.exp(-w * tau) / (2 * w), (tau, 0, sp.oo)) * 2
graphs = -(1 / hb) * (6 * lam) ** 2 * (theta / 12 + dumb / 8)          # Delta E from log Z = -E T/hbar, weight exp(S_L/hbar) continued
print("P0 anharmonic oscillator: Rayleigh-Schroedinger second order =", sp.simplify(RS), ";  two-loop graphs with the rule =", sp.simplify(graphs),
      ";  equal:", sp.simplify(RS - graphs) == 0)
out["P0"] = {"RS": str(sp.simplify(RS)), "graphs": str(sp.simplify(graphs)), "equal": bool(sp.simplify(RS - graphs) == 0)}

# ------------------------------------------------------------------ P1: form-type term, d = 0, two loops (physical quantum mechanics)
x1, x2, x3 = sp.symbols("x1 x2 x3", real=True)
F = sp.Function("F")(x1, x2, x3); xs = (x1, x2, x3)
qh = lambda i, f: xs[i] * f
ph = lambda i, f: -sp.I * hb * sp.diff(f, xs[i])                       # physical: [q, p] = i hbar
def fh(f):
    for i in range(3): f = qh(i, f)
    return f
def gh(f):
    for i in range(3): f = ph(i, f)
    return f
comm = sp.expand(fh(gh(F)) - gh(fh(F)))
wq = lambda i, f: (qh(i, ph(i, f)) + ph(i, qh(i, f))) / 2
single = sum(wq(i, wq(j, F)) for i, j in ((0, 1), (0, 2), (1, 2)))
c1, c3 = sp.symbols("c1 c3")
res = sp.expand(comm - c1 * single - c3 * F)
sol = sp.solve([sp.Eq(res.coeff(sp.Derivative(F, x1, x2)), 0), sp.Eq(res.coeff(F), 0)], [c1, c3], dict=True)[0]
print("P1 quantum mechanics, [q,p] = i hbar: [q1q2q3, p1p2p3] = c1 Weyl(single) + c3, c1 =", sol[c1], ", c3 =", sol[c3],
      ", residual", sp.simplify(res.subs(sol)), ";  c3/c1 =", sp.simplify(sol[c3] / sol[c1]),
      "  (rule: (i hbar)^2/4 = -hbar^2/4 ;  real weight would give +hbar^2/4)")
out["P1"] = {"c1": str(sol[c1]), "c3": str(sol[c3]), "c3/c1": str(sp.simplify(sol[c3] / sol[c1]))}

# ------------------------------------------------------------------ P3: Chern-Simons level against the chiral anomaly (d = 1, one loop)
# boundary (1,0) wheel with two vertices, tree-normalized kernel, holomorphic trace int(.) dzb^dz = i dxdy (Witt-unit),
# relative holomorphic test jet z:  sum over the two marks of Tr(K_L P z), times the symmetry factor 1/2.
mp.mp.dps = 20
vals = {}
for L in (mp.mpf(1), mp.mpf(3)):
    c = 1 / (2j * mp.pi)
    # K_L = c exp(-r^2/4L) dzb/(2L) ; P = -c exp(-r^2/4L)/z ; z * P = -c exp(-r^2/4L) ; angular integral trivial
    val = 2 * 1j * mp.quad(lambda r: (c / (2 * L)) * mp.exp(-r * r / (4 * L)) * (-c) * mp.exp(-r * r / (4 * L)) * 2 * mp.pi * r, [0, mp.inf]) / 2
    vals[str(L)] = val
    print(f"P3 wheel (L = {mp.nstr(L,3)}): one-loop coefficient = {mp.nstr(val, 12)} ;  1/(4 pi i) = {mp.nstr(1/(4j*mp.pi), 12)} ;  ratio = {mp.nstr(val/(1/(4j*mp.pi)), 6)}")
loop = vals["1.0"]
k = 1
tree_phys = 1j * k / (4 * mp.pi)                 # physical weight exp(i S_L), S_L = (k/4 pi) int A dA : i k/(4 pi) against the form
tree_chain = k / (4 * mp.pi)                     # the same real coupling used with real hbar against the same trace
print("P3: loop/tree, physical weight:", mp.nstr(loop / tree_phys, 8), " (real: an integer level can cancel the anomaly);",
      " chain-style real weight:", mp.nstr(loop / tree_chain, 8), " (imaginary: no real level could)")
out["P3"] = {"loop": str(loop), "loop/tree physical": str(loop / tree_phys), "loop/tree real weight": str(loop / tree_chain)}

# ------------------------------------------------------------------ P4 (reported exact result): Chern-Simons unknot, SU(2) fundamental
kk = sp.symbols("k", positive=True)
ser = sp.series(2 * sp.cos(sp.pi / (kk + 2)), kk, sp.oo, 4)
xx = sp.symbols("x")
print("P4: <unknot> = 2 cos(pi/(k+2)) =", ser, ";  as a function of x = 2 pi i/(k+2): 2 cosh(x/2) =", sp.series(2 * sp.cosh(xx / 2), xx, 0, 4))
out["P4"] = str(ser)

# ------------------------------------------------------------------ I8 arithmetic
from fractions import Fraction as Fr
# The chain's own numbers (reported: AUDIT-units section 9.3, agent A's units): stripped G = U = -1/8, W = 1/2,
# per unit trace volume v = -1/64 times these; loop multiplier L = 4 * (-1)^7 * H^2 * (T pi^10), classical C = -1/55296.
v = Fr(-1, 64)
W, G, U = v * Fr(1, 2), v * Fr(-1, 8), v * Fr(-1, 8)
H2 = G ** 3 * U / W ** 6
Cc = Fr(-1, 55296)
T_joint = Fr(1, 248832)                           # times pi^-10, holomorphic-trace frame (calibrated sign)
L_chain = 4 * (-1) ** 7 * H2 * T_joint
L_phys = 4 * (-1) ** 7 * (-H2) * T_joint          # hbar_formal^2 = -hbar^2  (equivalently every coupling x (+-i): H^2 -> -H^2)
print("I8: H^2 =", H2, "; chain (real weight against the holomorphic trace): L =", L_chain, ", target =", -Cc / L_chain,
      ";  physical weight: L =", L_phys, ", target =", -Cc / L_phys)
# the classical multiplier under a common factor f on all couplings: K5^3 U^4 w/G^5 -> f^(3+4-1-5) = f ; loop: G^7 U^5 w^13 -> f^(-1)
print("    scaling check: common factor f on (W,G,U,K5): classical x f, loop x 1/f, target x f^2 ; f = +-i gives -1")
out["I8"] = {"H2": str(H2), "L_chain": str(L_chain), "target_chain": str(-Cc / L_chain), "L_phys": str(L_phys), "target_phys": str(-Cc / L_phys)}
json.dump(out, open("../phase_checks.json", "w"), indent=1)
