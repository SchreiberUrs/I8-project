"""Test C, part 1: the fibre-integrated ordered product of the five extended edge forms on theta(1,2,2), d = r = 1.
Exact (symbolic in T1..T5, kB, kC).  Compares with the 'separated' expression
    eps * (2 pi i)^-2 * D_Z * (T_B T_C / U) * du_B ^ du_C ^ alpha ,   alpha = (A dB dC - B dA dC + C dA dB)/(8 pi U^(3/2))
i.e.  f_m = eps * (-1)^m * (2 pi i)^-2 * kB kC * T_m / (8 pi U^(5/2))   (m = 1..5, coefficient of dT_{12345 without m}),
equivalently  R_m = 32 * eps * (-1)^m * kB kC * prod(T) / U .   eps = +1: split;  eps = -1: joint.
"""
import sympy as sp, json, time
from engine import Graph

t0 = time.time()
kB, kC = sp.symbols("kB kC")
# vertices: L = 0 (root), B1 = 1, C1 = 2, R = 3 ; reference edge order a1, b1, b2, c1, c2 (oriented L -> R)
g = Graph(4, [(0, 3), (0, 1), (1, 3), (0, 2), (2, 3)], {1: kB, 2: kC})
T = g.T
A_, B_, C_ = T[0], T[1] + T[2], T[3] + T[4]
U = A_ * B_ + B_ * C_ + C_ * A_
prodT = sp.prod(T)
out = {}
eps_seen = set()
for m in range(5):
    Q = g.Q_poly(m)
    R, detA = g.gauss(Q)
    ratio = sp.simplify(R / (32 * kB * kC * prodT / U))
    detcheck = sp.simplify(detA - U / (8 * prodT))
    eps = sp.nsimplify(ratio / (-1) ** (m + 1))      # m is 0-based here: (-1)^(m_1based) = (-1)^(m+1)
    out[f"m={m+1}"] = {"R_m / (32 kB kC prodT / U)": str(ratio), "eps": str(eps), "detA - U/(8 prodT)": str(detcheck)}
    eps_seen.add(str(eps))
    print(f"mark m={m+1}:  R_m/(32 kB kC prod(T)/U) = {ratio}   eps = {eps}   det check: {detcheck}")
print("eps values:", eps_seen, "  (eps=+1 split, eps=-1 joint)")
# independent order control: a different edge order must change f only by the Koszul sign of permuting the 4 odd p's
import itertools
ctrl = []
for perm in [(1, 0, 2, 3, 4), (4, 3, 2, 1, 0), (2, 0, 4, 1, 3)]:
    for m in (0, 3):
        Q1 = g.Q_poly(m, list(perm))
        Q0 = g.Q_poly(m)
        seq = [e for e in perm if e != m]
        inv = sum(1 for i in range(4) for j in range(i + 1, 4) if seq[i] > seq[j])
        ok = sp.expand(Q1 - (-1) ** inv * Q0) == 0
        ctrl.append(ok)
print("edge-order controls (Koszul sign of the odd p's only):", ctrl)
out["eps_values"] = sorted(eps_seen)
out["order_controls"] = [bool(x) for x in ctrl]
out["seconds"] = round(time.time() - t0, 1)
json.dump(out, open("../toy11_form.json", "w"), indent=1)
print("seconds", out["seconds"])
