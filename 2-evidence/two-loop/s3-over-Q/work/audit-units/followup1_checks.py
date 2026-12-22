#!/usr/bin/env python3
"""FOLLOWUP-001: (a) with the measured speeds, the trace-frame couplings and the target; (b) the target of the files'
chain depends on the normalization of the stripping charges (sigma^-12), the consistent chain does not;
(c) A's RESPONSE-054 row 1 and where it differs.  Exact rationals."""
import json
from fractions import Fraction as F
sp = json.load(open("speeds_trace_frame_out.json"))
absv = F(sp["abs_det_C"]); v = -absv            # sign as in pi0 stage 6 (ordered interior products); only v^2 enters c
out = {"abs_v_measured": str(absv)}
s_mu, s_ga = F(-1, 4), F(-1, 8); kin, E, geo, J, K = F(-1, 4), F(-1, 2), F(2), F(1), F(-8)
hbar2, T, bk3 = F(4), F(-1, 2**10 * 243), 8 * F(1, 2**29 * 27)
def coup(vol):  # couplings per unit of a frame in which the six-charge volume is 'vol'
    return kin*s_mu*s_ga/vol, E*s_mu**2*s_ga/(geo*vol), J*s_ga**3/vol, K*s_mu**4*s_ga/vol
def c_of(W, G, U, K5):
    w = 1/W; cl = K5**3*U**4*w/G**5*bk3; lp = hbar2*T*(-G)**7*U**5*w**13; return -cl/lp
Ws, Gs, Us, Ks = coup(v)                 # files: stripped
Wx, Gx, Ux, Kx = coup(F(1))              # trace frame (unit-speed): per unit spectator volume
out["stripped"] = [str(x) for x in (Ws, Gs, Us, Ks)]
out["trace_frame"] = [str(x) for x in (Wx, Gx, Ux, Kx)]
out["c_files"] = str(c_of(Ws, Gs, Us, Ks)); out["c_trace_frame"] = str(c_of(Wx, Gx, Ux, Kx))
# (b) rescale the stripping charges by sigma: their speeds become sigma/2, v -> sigma^6 v
inv = {}
for sigma in (F(2), F(1, 3), F(-5, 7)):
    vs = sigma**6 * v
    inv[str(sigma)] = {"c_files": str(c_of(*coup(vs))), "c_trace_frame": str(c_of(Wx, Gx, Ux, Kx)),
                       "ratio_files": str(c_of(*coup(vs)) / c_of(*coup(v)))}
out["stripping_normalization_dependence"] = inv
# (c) A RESPONSE-054 §2 in A's four-creator units: G = U = -1/8, w = 2, K5 = beta kappa/4 = alpha/2
G, U, w = F(-1, 8), F(-1, 8), F(2)
H2 = G**3*U*w**6
out["A_H2"] = str(H2)                                     # 1/64  -> A: hbar_eff^2 = hbar_str^2/64
out["A_H2_if_couplings_per_unit_trace_volume"] = str((G*v)**3*(U*v)*(w/v)**6)   # 64 = v^-2 * 1/64
out["A_loop_row1"] = str(4*(-1)**7*H2*T)                   # +1/(2^14 243)
out["A_loop_row1_corrected"] = str(4*(-1)**7*H2/v**2*T)    # +1/(2^2 243)
out["A_classical_row1"] = str(-F(1, 2**11*27))
out["A_c_row1"] = str(-F(-1, 2**11*27)/(4*(-1)**7*H2*T))
out["A_c_row1_corrected"] = str(-F(-1, 2**11*27)/(4*(-1)**7*H2/v**2*T))
p = 67108859
out["c_trace_frame_mod_p"] = 9*pow(512, p-2, p) % p
for k, x in out.items(): print(k, "=", x)
json.dump(out, open("followup1_checks_out.json", "w"), indent=1)
