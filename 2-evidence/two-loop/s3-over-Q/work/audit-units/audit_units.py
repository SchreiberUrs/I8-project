#!/usr/bin/env python3
"""Unit audit of the S3 constant c (factor 2^12). Exact rational arithmetic, single core, seconds.
Independent auditor, 25 Nov 2026. Reads no project file; every input is typed in with its source."""
from fractions import Fraction as F
from itertools import permutations, combinations
import random, json, sys

out = {}
def show(k, v): out[k] = str(v); print(k, "=", v)

# ---------------------------------------------------------------- 1. the measured residue
p = 67108859
inv = lambda a: pow(a % p, p - 2, p)
c_meas = 40501245                                      # RESPONSE-055
show("c_meas*512 mod p", c_meas * 512 % p)             # expect 9
show("c_meas == 72/4096 mod p", c_meas == 72 * inv(4096) % p)
show("b3 = -c mod p", (-c_meas) % p)                   # expect 26607614
show("72 mod p is c_meas", c_meas == 72)

# ---------------------------------------------------------------- 2. inputs of the target, as stated in the files
# stage 6 (free_top_bridge.py), stage 7, CONVENTIONS-units.md
s_mu, s_ga = F(-1, 4), F(-1, 8)                         # unit reduced inputs -> physical ghost amplitudes
v = F(-1, 64)                                          # ordered six-charge restoration of the spectator volume
kin_read = F(-1, 4)                                    # physical kinetic midpoint, unit ghosts, per unit spectator volume
E_read, geo_read = F(-1, 2), F(2)                      # Einstein control: physical action; geometric unit cubic read
J_read = F(1)                                          # CS coefficient in component-ghost units
bk = F(1)                                              # beta*kappa_seed, set to 1 (all formulas are homogeneous)
K_read = F(-8) * bk                                    # quintic read such that K5 = K_read*s_mu^4 s_ga / v = -bk/4

def couplings(vol):
    """the four couplings per unit of a spectator frame whose volume, measured as in stage 6, is vol.
       vol = v gives the 'stripped' units of the files; vol = 1 gives couplings per unit spectator volume."""
    W = kin_read * s_mu * s_ga / vol
    G = E_read * s_mu**2 * s_ga / (geo_read * vol)
    U = J_read * s_ga**3 / vol
    K5 = K_read * s_mu**4 * s_ga / vol
    return W, G, U, K5

W, G, U, K5 = couplings(v)
show("stripped W,G,U,K5", (W, G, U, K5))               # expect 1/2, -1/8, 1/8, -1/4
show("G^7 U^5 / W^13 (stripped)", G**7 * U**5 / W**13) # expect -2^-23
show("b_tw = K5 W^2/G^3 (stripped)", K5 * W**2 / G**3) # expect +32
show("hbar_eff^2/hbar^2 = G^3 U/W^6 (stripped)", G**3 * U / W**6)  # expect -1/64

# ---------------------------------------------------------------- 3. the target, in units hbar_phys^2 kappa11^4 / pi^10 (pi stripped)
hbar2 = F(4)                                           # hbar_str = 2 kappa^2 hbar_phys  (CONVENTIONS, last paragraph)
T = F(-1, 2**10 * 243)                                 # (2 pi i)^-10 / 243 with pi^-10 stripped (REPORT-pi0-T)
alpha3 = F(1, 2**29 * 27)                              # CPY alpha = l11^6/384, l11^6 = 4 pi^2 lP^6, lP^9 = 2 hbar kappa^2/(2pi)^8
# check alpha3: alpha^3 = (4pi^2)^3 lP^18 / 384^3, lP^18 = 4 hbar^2 kappa^4 / (2pi)^16
show("alpha^3 check", F(64 * 4, 2**16 * 384**3) == alpha3)
bk3 = 8 * alpha3                                       # alpha = beta kappa / 2  (Gate A2 §7, reported)

def target(vol, Gloop_sign=-1):
    W, G, U, K5 = couplings(vol)
    w = 1 / W
    Gl = Gloop_sign * G                                # Addendum 04: package BF = - classical BF
    classical = K5**3 * U**4 * w / G**5 * bk3          # coefficient of N.P   (bk=1 above, so K5^3 carries (beta kappa)^3 via bk3)
    loop = hbar2 * T * Gl**7 * U**5 * w**13            # coefficient of N.A
    return classical, loop, -classical / loop

cl_s, lp_s, c_s = target(v)
show("classical multiplier (stripped)", cl_s)          # compare A: -1/(2^28 27) up to the sign convention of K5
show("loop multiplier (stripped)", lp_s)               # compare A: +1/(2^31 243)
show("c_target (stripped units)", c_s)                 # expect +72
cl_x, lp_x, c_x = target(F(1))
show("classical multiplier (per unit spectator volume)", cl_x)
show("loop multiplier (per unit spectator volume)", lp_x)
show("c_target (per unit spectator volume)", c_x)      # expect +9/512
show("ratio c_x/c_s", c_x / c_s)                       # expect v^2 = 1/4096
show("v^2", v**2)
# scaling law: c is proportional to the square of the overall action normalization
for lam in (F(2), F(-3, 7), F(1, 5)):
    W, G, U, K5 = couplings(v)
    # rescale every coupling by lam (overall action normalization), keep hbar
    Wl, Gl_, Ul, Kl = lam * W, lam * G, lam * U, lam * K5
    c_l = -(Kl**3 * Ul**4 / Wl / Gl_**5 * bk3) / (hbar2 * T * (-Gl_)**7 * Ul**5 / Wl**13)
    assert c_l == lam**2 * c_s
show("c proportional to (action normalization)^2", True)
# field rescalings leave c unchanged
for a, cc in ((F(3), F(-2)), (F(1, 2), F(5))):
    W, G, U, K5 = couplings(v)
    W2, G2, U2, K2 = W * a * cc, G * a * a * cc, U * cc**3, K5 * cc * a**4
    c2 = -(K2**3 * U2**4 / W2 / G2**5 * bk3) / (hbar2 * T * (-G2)**7 * U2**5 / W2**13)
    assert c2 == c_s
show("c invariant under field rescalings", True)
# which single inputs could give exactly 2^12: exponents of c in each input
show("c exponents", "K5^3, U^-1, G^-12, w^-12 (W^+12), hbar^-2, T^-1, overall action scale^+2")

# ---------------------------------------------------------------- 4. package-side factors
def poch(x, k):
    r = F(1)
    for i in range(k): r *= x + i
    return r
from math import factorial
periods = {}
for shape in ((1, 6, 6), (2, 5, 6), (3, 4, 6), (3, 5, 5), (4, 4, 5)):
    m = [L - 1 for L in shape]; e = [5 - mi for mi in m]
    Edir = poch(F(1, 2), e[0]) * poch(F(1, 2), e[1]) * poch(F(1, 2), e[2]) / poch(F(3, 2), sum(e))
    val = Edir / 4 / (factorial(m[0]) * factorial(m[1]) * factorial(m[2]))   # package: X/4 times simplex volumes 1/m!
    periods["".join(map(str, shape))] = str(val)
show("scalar periods (package normalization)", periods)  # expect 1/633600, 1/1140480, 1/1330560, 1/3193344, 1/3991680
# alpha_Gamma = dx1 dx2/(8 pi sqrt(x1 x2 x3)) has mass 1/4: (1/8pi) Gamma(1/2)^3/Gamma(3/2) = (1/8pi)(2 pi) = 1/4
show("alpha_Gamma mass", F(1, 8) * 2)
# D(T) = 243 D_Z: the package rows V = (-2,1),(1,-2),(1,1) against Z = (1,0),(0,1),(-1,-1)
def det(M):
    M = [r[:] for r in M]; n = len(M); d = F(1)
    for c in range(n):
        piv = next((i for i in range(c, n) if M[i][c] != 0), None)
        if piv is None: return F(0)
        if piv != c: M[c], M[piv] = M[piv], M[c]; d = -d
        d *= M[c][c]
        for i in range(c + 1, n):
            f = M[i][c] / M[c][c]
            M[i] = [x - f * y for x, y in zip(M[i], M[c])]
    return d
random.seed(5)
ratios = set()
for trial in range(5):
    h = [[F(random.randint(-3, 3)) for _ in range(5)] for _ in range(10)]
    split = (4, 3, 3); path = [0] * split[0] + [1] * split[1] + [2] * split[2]
    V = [(-2, 1), (1, -2), (1, 1)]; Z = [(1, 0), (0, 1), (-1, -1)]
    DV = det([[V[path[j]][s] * h[j][c] for s in range(2) for c in range(5)] for j in range(10)])
    DZ = det([[Z[path[j]][s] * h[j][c] for s in range(2) for c in range(5)] for j in range(10)])
    if DZ: ratios.add(DV / DZ)
show("D_package / D_Z on random momenta", sorted(ratios))   # expect {243}
show("(2 pi i)^-10/243 numeric denominator", 2**10 * 243)    # 248832
# one complex heat kernel K = exp(-r^2/2e) dzbar/(4 pi i e): int K ^ dz = (1/(4 pi i e)) * (2i) * (2 pi e) = 1
show("int K^dz (coefficient of pi cancels)", F(2, 4) * 2)
json.dump(out, open("audit_units_out.json", "w"), indent=1)

# ---------------------------------------------------------------- 5. sensitivity of c to each input of the conversion
base = c_s
def c_with(**kw):
    global s_mu, s_ga, v, kin_read, E_read, geo_read, J_read, K_read, hbar2, T
    saved = dict(s_mu=s_mu, s_ga=s_ga, v=v, kin_read=kin_read, E_read=E_read, geo_read=geo_read,
                 J_read=J_read, K_read=K_read, hbar2=hbar2, T=T)
    globals().update(kw)
    val = target(v)[2]
    globals().update(saved)
    return val
sens = {}
for name in ("s_mu", "s_ga", "v", "kin_read", "E_read", "geo_read", "J_read", "K_read", "hbar2", "T"):
    sens[name] = str(c_with(**{name: 2 * globals()[name]}) / base)
show("c(input doubled)/c, stripped chain with v as used", sens)
# the files' chain uses the same v both to define stripped couplings and nowhere in the loop parameter;
# the consistent chain (couplings per unit spectator volume) is target(1):
show("consistent chain: c independent of v", all(
    (lambda vv: (globals().__setitem__('v', vv), target(F(1))[2])[1])(vv) == c_x for vv in (F(-1, 64), F(1, 3), F(7))))
v = F(-1, 64)
show("c_x mod p", (9 * inv(512)) % p)
json.dump(out, open("audit_units_out.json", "w"), indent=1)
