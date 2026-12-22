"""Test C, part A (exact rational arithmetic, no hand algebra for the comparison form).
Engine result (toy11_form.py, symbolic):  R_m = (-1)^(m-1) * 32 kB kC prod(T)/U,  det A = U/(8 prod T),  hence
    f_m = (2 pi i)^-2 pi^-1 * (2 sqrt 2)/(4*8^4) * T_m^(-3/2) prod_{e != m} T_e^(-5/2) (det A)^(-3/2) R_m .
Separated form:  S = (2 pi i)^-2 (dy_A ^ dy_B) ^ alpha,  y_A = u(a1), y_B = u(b1) at the saddle zb = A^-1 k,
    alpha = (A dB dC - B dA dC + C dA dB)/(8 pi U^(3/2))   [pi0, REPORT-pi0-integral; cycle order (A,B)].
Both are multiplied by (2 pi i)^2 * 8 pi * U^(3/2) to make them rational, and compared exactly at random rational points.
"""
import sympy as sp, json, random
from engine import Graph

random.seed(1126)
kB, kC = sp.symbols("kB kC")
g = Graph(4, [(0, 3), (0, 1), (1, 3), (0, 2), (2, 3)], {1: kB, 2: kC})
T = g.T
Am = g.laplacian()
zeta = Am.LUsolve(sp.Matrix([kB, kC, 0]))
zb = {0: sp.Integer(0), 1: zeta[0], 2: zeta[1], 3: zeta[2]}
u = [(zb[a] - zb[b]) / (2 * T[e]) for e, (a, b) in enumerate(g.edges)]
grad = [[sp.diff(u[j], T[i]) for i in range(5)] for j in (0, 1)]     # d y_A, d y_B

def wedge_sign(idx):
    inv = sum(1 for i in range(len(idx)) for j in range(i + 1, len(idx)) if idx[i] > idx[j])
    return -1 if inv % 2 else 1

res = {"points": [], "eps": []}
for trial in range(12):
    sub = {T[i]: sp.Rational(random.randint(1, 60), random.randint(1, 60)) for i in range(5)}
    sub.update({kB: sp.Rational(random.randint(1, 9), 7), kC: sp.Rational(-random.randint(1, 9), 5)})
    Tv = [sub[t] for t in T]
    Av, Bv, Cv = Tv[0], Tv[1] + Tv[2], Tv[3] + Tv[4]
    Uv = Av * Bv + Bv * Cv + Cv * Av
    gy = [[sp.Rational(x.subs(sub)) for x in row] for row in grad]
    uv = [sp.Rational(x.subs(sub)) for x in u]
    kir = (uv[2] - uv[1], uv[4] - uv[3], uv[0] + uv[1] + uv[3], Tv[0]*uv[0] - Tv[1]*uv[1] - Tv[2]*uv[2])
    rho = {}
    for i in range(5):
        for j in range(i + 1, 5):
            c = gy[0][i] * gy[1][j] - gy[0][j] * gy[1][i]
            if c != 0:
                rho[(i, j)] = c
    al = {}
    for (i, j), c in [((1, 3), Av), ((1, 4), Av), ((2, 3), Av), ((2, 4), Av),
                      ((0, 3), -Bv), ((0, 4), -Bv), ((0, 1), Cv), ((0, 2), Cv)]:
        al[(i, j)] = al.get((i, j), 0) + c
    row = {}
    for m in range(5):
        mono = tuple(i for i in range(5) if i != m)
        Sm = 0
        for a_, ca in rho.items():
            for b_, cb in al.items():
                if set(a_) & set(b_):
                    continue
                idx = a_ + b_
                if tuple(sorted(idx)) == mono:
                    Sm += wedge_sign(idx) * ca * cb
        prodT = sp.prod(Tv)
        Rm = (-1) ** m * 32 * sub[kB] * sub[kC] * prodT / Uv          # engine, m 0-based
        fm = sp.Rational(1, 32) * Tv[m] / prodT * Rm                  # f_m * (2 pi i)^2 * 8 pi U^(3/2)
        row[m + 1] = (sp.Rational(fm / Sm), sp.Rational(Sm / (sub[kB] * sub[kC] * Tv[m] / Uv)))
    res["points"].append({"T": [str(x) for x in Tv], "kirchhoff": [str(x) for x in kir],
                          "f_over_S": {k: str(v[0]) for k, v in row.items()},
                          "S_over_[kBkC T_m/U]": {k: str(v[1]) for k, v in row.items()}})
    res["eps"].append(sorted(set(str(v[0]) for v in row.values())))
    print(trial, "f_m/S_m:", [str(row[m][0]) for m in range(1, 6)], " S_m/(kB kC T_m/U):", [str(row[m][1]) for m in range(1, 6)],
          " Kirchhoff:", [str(x) for x in kir])
flat = sorted(set(x for e in res["eps"] for x in e))
res["verdict"] = {"f = eps * S with eps in": flat, "meaning": "eps=-1 joint, eps=+1 split"}
print("f_m = eps * S_m with eps in", flat)
json.dump(res, open("../toy11_A.json", "w"), indent=1)
