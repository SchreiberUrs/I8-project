"""Test C, part C: value of the five upper-face integrals  F_m = int_{[0,1]^4, T_m = 1} T_m / U^(5/2) dT  by quadrature
(mpmath tanh-sinh; ordinary positive measure; no orientation).  U = AB+BC+CA, A = T1, B = T2+T3, C = T4+T5.
Reduction (exact): B = T2+T3 and C = T4+T5 have the triangular density p(s) = s (0<s<1), 2-s (1<s<2).
 m = 1: F_1 = int p(B) p(C) (B + C + BC)^(-5/2) dB dC
 m = 2,3 (T on path B fixed to 1, so B = 1 + t, t uniform): F_2 = int_0^1 dA int_1^2 dB int p(C) dC (AB+BC+CA)^(-5/2),
          with the A-integral done in closed form: 2/(3(B+C)) [ (BC)^(-3/2) - (B+C+BC)^(-3/2) ];  m = 4,5 equal by symmetry.
Expected from the projective (Dirichlet) evaluation:  F_1 + 4 F_2 = 8 pi * I[1] = 8 pi/12 = 2 pi/3.
"""
import mpmath as mp, json
mp.mp.dps = 20
p = lambda s: s if s < 1 else 2 - s
F1 = mp.quad(lambda B, C: p(B) * p(C) * (B + C + B * C) ** mp.mpf(-2.5), [0, 1, 2], [0, 1, 2])
inner = lambda B, C: 2 / (3 * (B + C)) * ((B * C) ** mp.mpf(-1.5) - (B + C + B * C) ** mp.mpf(-1.5))
F2 = mp.quad(lambda B, C: p(C) * inner(B, C), [1, 2], [0, 1, 2])
tot = F1 + 4 * F2
print("F_1 =", mp.nstr(F1, 12), " F_2 =", mp.nstr(F2, 12), " F_1 + 4 F_2 =", mp.nstr(tot, 12), " 2 pi/3 =", mp.nstr(2 * mp.pi / 3, 12),
      " difference =", mp.nstr(tot - 2 * mp.pi / 3, 3))
json.dump({"F1": str(F1), "F2": str(F2), "sum": str(tot), "two_pi_over_3": str(2 * mp.pi / 3), "difference": str(tot - 2 * mp.pi / 3),
           "I[1] = sum/(8 pi)": str(tot / (8 * mp.pi)), "expected I[1]": "1/12"}, open("../toy11_C.json", "w"), indent=1)
