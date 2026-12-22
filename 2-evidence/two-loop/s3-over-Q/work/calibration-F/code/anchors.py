"""Anchors A and B: the two solved pure sectors, evaluated by the SAME definition as test C
(scale-L defect = sum over edges of: K_L on that edge, P(0,L) = int_0^L p_T dT on the others), tree-normalized kernel.

A (d = 0, r = 1): theta(1,1,1) in topological quantum mechanics.
   K_L(t) = exp(-t^2/4L)/(2 sqrt(pi L)) dt,   p_T(t) = -(1/sqrt pi) exp(-t^2/4T) t/(4 T^(3/2)),
   P(0,L)(t) = -(1/2) sgn(t) erfc(|t|/(2 sqrt L)).
   Known answer: (labelled triple contraction)/(single contraction) = +1/4 in units of (edge factor)^2
   [Moyal: 2 sinh(h Pi/2) = h Pi + h^3 Pi^3/24 + ...; Grady-Li-Li arXiv:1507.01812; Gaiotto-Kulp-Wu arXiv:2403.13049 (3.28)].
   Independent check here: Weyl algebra with three labelled pairs, by differential operators.
B (d = 1, r = 0): theta(1,1,1) for a free beta-gamma system, Witt-unit coordinates z = (x+iy)/sqrt2,
   holomorphic trace int(.) dzb^dz = i int(.) dx dy.
   K_L = (1/(2 pi i)) exp(-z zb/2L) dzb/(2L),  p_T = -(1/(2 pi i)) exp(-z zb/2T) zb/(2 T^2),
   P(0,L) = -(1/(2 pi i z)) exp(-z zb/2L).
   Known answer: with OPE coefficient c (propagator c/z) the lambda-bracket of the triple contraction is
   c^2 lambda^2/2 times the single one (residue of e^{lambda z}/z^3); here c = -1/(2 pi i), so the ratio is
   (2 pi i)^-2 lambda^2/2 in the holomorphic-trace frame.
   Frame statement: for an action written against the real measure dx dy with a real coefficient, the pairing against
   the holomorphic trace is that coefficient divided by i, and the ratio becomes +lambda^2/(2 (2 pi)^2) > 0.
"""
import mpmath as mp, sympy as sp, json
mp.mp.dps = 25
out = {}

# ---------------- A: quadrature on the upper faces, two values of L ----------------
for L in (mp.mpf(1), mp.mpf(7) / 3):
    K = lambda t: mp.exp(-t * t / (4 * L)) / (2 * mp.sqrt(mp.pi * L))
    Pint = lambda t: mp.quad(lambda T: -(1 / mp.sqrt(mp.pi)) * mp.exp(-t * t / (4 * T)) * t / (4 * T ** mp.mpf(1.5)), [0, L])
    Pcl = lambda t: -mp.sign(t) * mp.erfc(abs(t) / (2 * mp.sqrt(L))) / 2
    chk = max(abs(Pint(t) - Pcl(t)) for t in (mp.mpf("0.3"), mp.mpf("-1.1"), mp.mpf("2.5")))
    val = 3 * mp.quad(lambda t: K(t) * Pcl(t) ** 2, [-mp.inf, 0, mp.inf])
    print(f"A: L = {mp.nstr(L,5)}: 3 * int K_L P^2 = {mp.nstr(val, 15)}   (P closed form vs quadrature: {mp.nstr(chk,3)});  tree: int K_L = {mp.nstr(mp.quad(K, [-mp.inf, 0, mp.inf]), 15)}")
    out[f"A_L={mp.nstr(L,5)}"] = str(val)

# ---------------- A: Weyl algebra, three labelled pairs ----------------
x1, x2, x3, h = sp.symbols("x1 x2 x3 hbar")
F = sp.Function("F")(x1, x2, x3)
xs = (x1, x2, x3)
qhat = lambda i, f: xs[i] * f
phat = lambda i, f: h * sp.diff(f, xs[i])                  # [q, p] = -hbar
def fhat(f):                                               # q1 q2 q3
    for i in range(3): f = qhat(i, f)
    return f
def ghat(f):                                               # p1 p2 p3
    for i in range(3): f = phat(i, f)
    return f
comm = sp.expand(fhat(ghat(F)) - ghat(fhat(F)))
def weyl_qp(i, f):                                         # Weyl(q_i p_i) = (q p + p q)/2
    return (qhat(i, phat(i, f)) + phat(i, qhat(i, f))) / 2
single = sum(weyl_qp(i, weyl_qp(j, F)) for i, j in ((0, 1), (0, 2), (1, 2)))   # Weyl symbol of Pi(f,g) = sum_{i<j} q_i q_j p_i p_j
c1, c3 = sp.symbols("c1 c3")
resid = sp.expand(comm - c1 * single - c3 * F)
sol = sp.solve([sp.Eq(resid.coeff(sp.Derivative(F, x1, x2)), 0), sp.Eq(resid.coeff(F), 0)], [c1, c3], dict=True)[0]
resid0 = sp.simplify(resid.subs(sol))
print("A (Weyl algebra): [q1q2q3, p1p2p3] = c1 * Weyl(sum_{i<j} q_i q_j p_i p_j) + c3 ;  c1 =", sol[c1], ", c3 =", sol[c3],
      ", residual:", resid0, ";  c3/c1^3 =", sp.simplify(sol[c3] / sol[c1] ** 3))
out["A_weyl"] = {"c1 (single contraction, per pattern)": str(sol[c1]), "c3 (triple contraction)": str(sol[c3]),
                 "residual": str(resid0), "c3/c1^3": str(sp.simplify(sol[c3] / sol[c1] ** 3))}

# ---------------- B: upper faces, holomorphic-trace frame ----------------
lam = mp.mpf("0.37")
for L in (mp.mpf(1), mp.mpf(5) / 2):
    # integrand: K_L P^2 e^{lam z} against dzb^dz = i dx dy ; angular average of e^{lam z}/z^2 over |z| = rho is lam^2/2 ;
    # polar coordinates of (x,y): z zb = r^2/2, i.e. |z| = r/sqrt2
    c = 1 / (2j * mp.pi)
    radial = lambda r: (c / (2 * L)) * mp.exp(-r * r / (4 * L)) * (c ** 2) * mp.exp(-r * r / (2 * L)) * (lam ** 2 / 2) * 2 * mp.pi * r
    val = 3 * 1j * mp.quad(radial, [0, mp.inf])
    tree = 1j * mp.quad(lambda r: (c / (2 * L)) * mp.exp(-r * r / (4 * L)) * 2 * mp.pi * r, [0, mp.inf])
    pred = (2j * mp.pi) ** -2 * lam ** 2 / 2
    print(f"B: L = {mp.nstr(L,4)}: 3 * Tr(K_L P^2 e^(lam z)) = {mp.nstr(val, 12)} ; (2 pi i)^-2 lam^2/2 = {mp.nstr(pred, 12)} ; tree Tr K_L = {mp.nstr(tree, 12)}")
    out[f"B_L={mp.nstr(L,4)}"] = {"value": str(val), "known": str(pred), "tree": str(tree)}
# angular average check of e^{lam z}/z^2
ang = mp.quad(lambda th: mp.exp(lam * mp.e ** (1j * th)) / mp.e ** (2j * th), [0, 2 * mp.pi]) / (2 * mp.pi)
print("B: angular average of e^(lam z)/z^2 on |z|=1:", mp.nstr(ang, 12), " lam^2/2 =", mp.nstr(lam ** 2 / 2, 12))
# frame statement
W_real = mp.mpf(1)                                         # action W_real * int dx dy beta dbar gamma (real coefficient)
W_hol = W_real / 1j                                        # the same action against int(.) dzb^dz = i int(.) dx dy
ratio_hol_frame_naive = (2j * mp.pi) ** -2 / W_real ** 2   # real number used with the holomorphic-frame constant
ratio_true = (2j * mp.pi) ** -2 / W_hol ** 2
print("B (frame): two-loop/tree per lam^2/2:  true =", mp.nstr(ratio_true, 8), "(= +1/(2 pi)^2, real OPE coefficient 1/(2 pi W) squared);",
      " real coefficient used with the holomorphic-frame constant =", mp.nstr(ratio_hol_frame_naive, 8))
out["B_frame"] = {"true": str(ratio_true), "real_coupling_with_hol_constant": str(ratio_hol_frame_naive)}
json.dump(out, open("../anchors.json", "w"), indent=1)
