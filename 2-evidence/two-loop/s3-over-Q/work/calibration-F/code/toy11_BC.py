"""Test C, parts B and C.
B. Wick signs: honest rule (one front-contraction operator for tree and loop: p-edges first, K last) against the
   package rule sigma_perm * (-1)^(m-1), for several colourings, slot orders and contraction orders; trees.
C. Numerical value of the face integrals (plain Monte Carlo on the faces T_m = 1; no orientation involved).
"""
import json, itertools, math
import numpy as np
from engine import honest_sign, package_sigma
out = {}
# ---------------- B. Wick signs ----------------
def col(name, verts, edges):
    word = []
    for v in verts:
        word += v
    return name, word, edges
M, G = 1, 0
colourings = [
    col("i: J at R",
        [[("L.M1", M), ("L.M2", M), ("L.G", G)], [("B.M1", M), ("B.Mx", M), ("B.G", G)],
         [("C.M1", M), ("C.M2", M), ("C.Gx", G)], [("R.G1", G), ("R.G2", G), ("R.G3", G)]],
        [("R.G1", "L.M1"), ("B.G", "L.M2"), ("R.G2", "B.M1"), ("L.G", "C.M1"), ("R.G3", "C.M2")]),
    col("i': as i, external M first at B1",
        [[("L.M1", M), ("L.M2", M), ("L.G", G)], [("B.Mx", M), ("B.M1", M), ("B.G", G)],
         [("C.M1", M), ("C.M2", M), ("C.Gx", G)], [("R.G1", G), ("R.G2", G), ("R.G3", G)]],
        [("R.G1", "L.M1"), ("B.G", "L.M2"), ("R.G2", "B.M1"), ("L.G", "C.M1"), ("R.G3", "C.M2")]),
    col("i'': as i, L slots (b1,a1), C slots (c2,c1)",
        [[("L.M2", M), ("L.M1", M), ("L.G", G)], [("B.M1", M), ("B.Mx", M), ("B.G", G)],
         [("C.M2", M), ("C.M1", M), ("C.Gx", G)], [("R.G1", G), ("R.G2", G), ("R.G3", G)]],
        [("R.G1", "L.M1"), ("B.G", "L.M2"), ("R.G2", "B.M1"), ("L.G", "C.M1"), ("R.G3", "C.M2")]),
    col("ii-a: J at C1",
        [[("L.M1", M), ("L.M2", M), ("L.G", G)], [("B.M1", M), ("B.Mx", M), ("B.G", G)],
         [("C.G1", G), ("C.G2", G), ("C.Gx", G)], [("R.M1", M), ("R.M2", M), ("R.G", G)]],
        [("L.G", "R.M1"), ("B.G", "L.M1"), ("R.G", "B.M1"), ("C.G1", "L.M2"), ("C.G2", "R.M2")]),
    col("ii-b: J at C1, B1 reversed",
        [[("L.M1", M), ("L.M2", M), ("L.G", G)], [("B.M1", M), ("B.Mx", M), ("B.G", G)],
         [("C.G1", G), ("C.G2", G), ("C.Gx", G)], [("R.M1", M), ("R.M2", M), ("R.G", G)]],
        [("R.G", "L.M1"), ("L.G", "B.M1"), ("B.G", "R.M1"), ("C.G1", "L.M2"), ("C.G2", "R.M2")]),
    col("iii: J at B1 (external G at B1, external M at C1)",
        [[("L.M1", M), ("L.M2", M), ("L.G", G)], [("B.G1", G), ("B.G2", G), ("B.Gx", G)],
         [("C.M1", M), ("C.Mx", M), ("C.G", G)], [("R.M1", M), ("R.M2", M), ("R.G", G)]],
        [("L.G", "R.M1"), ("B.G1", "L.M1"), ("B.G2", "R.M2"), ("C.G", "L.M2"), ("R.G", "C.M1")]),
]
out["B"] = {}
for name, word, edges in colourings:
    sig = package_sigma(word, edges)
    row = []
    order_ok = True
    for m in range(5):
        sH, rest = honest_sign(word, edges, m)
        # independence of the order in which the four (even) p-contractions are performed
        others = [e for e in range(5) if e != m]
        for perm in itertools.permutations(others):
            s2, _ = honest_sign(word, edges, m, list(perm))
            order_ok &= (s2 == sH)
        row.append(sH)
    s1 = [row[m] * sig * (-1) ** m for m in range(5)]          # honest / (sigma_perm * (-1)^(m-1)), m 0-based
    # wrong-operator-order control: contract K FIRST instead of last
    print(f"{name:55s} sigma_pkg={sig:+d}  honest s_H(m)={row}  s_H/(sigma*(-1)^(m-1))={s1}  p-order independent: {order_ok}")
    out["B"][name] = {"sigma_pkg": sig, "s_H": row, "ratio": s1, "p_order_independent": order_ok}

# trees: one edge, K0.  Several vertex pairs.
trees = [
    ("BF-BF tree", [("1.M1", M), ("1.M2", M), ("1.G", G), ("2.M1", M), ("2.M2", M), ("2.G", G)], [("1.G", "2.M1")]),
    ("BF-BF tree, second slot", [("1.M1", M), ("1.M2", M), ("1.G", G), ("2.M1", M), ("2.M2", M), ("2.G", G)], [("1.G", "2.M2")]),
    ("BF-BF tree, other direction", [("1.M1", M), ("1.M2", M), ("1.G", G), ("2.M1", M), ("2.M2", M), ("2.G", G)], [("2.G", "1.M2")]),
    ("BF-J tree", [("1.M1", M), ("1.M2", M), ("1.G", G), ("2.G1", G), ("2.G2", G), ("2.G3", G)], [("2.G2", "1.M1")]),
    ("J-BF tree", [("2.G1", G), ("2.G2", G), ("2.G3", G), ("1.M1", M), ("1.M2", M), ("1.G", G)], [("2.G2", "1.M2")]),
]
out["B_trees"] = {}
for name, word, edges in trees:
    sH, rest = honest_sign(word, edges, 0)
    sig = package_sigma(word, edges)
    print(f"{name:35s} honest={sH:+d} package deletion rule={sig:+d} ratio={sH*sig:+d}")
    out["B_trees"][name] = {"honest": sH, "package": sig, "ratio": sH * sig}

# ---------------- C. face integrals, plain Monte Carlo ----------------
rng = np.random.default_rng(20261126)
N = 4_000_000
tot = 0.0; err2 = 0.0; faces = []
for m in range(5):
    X = rng.random((N, 5)); X[:, m] = 1.0
    a = X[:, 0]; b = X[:, 1] + X[:, 2]; c = X[:, 3] + X[:, 4]
    Uv = a * b + b * c + c * a
    vals = X[:, m] / Uv ** 2.5
    faces.append(float(vals.mean()))
    tot += vals.mean(); err2 += vals.var() / N
print(f"sum over the five faces T_m=1 of int T_m/U^(5/2) = {tot:.4f} +- {math.sqrt(err2):.4f} ;  2 pi/3 = {2*math.pi/3:.4f};  faces: {[round(x,4) for x in faces]}")
out["C"] = {"sum_faces": tot, "mc_error": math.sqrt(err2), "two_pi_over_3": 2 * math.pi / 3, "faces": faces, "N": N}
json.dump(out, open("../toy11_BC.json", "w"), indent=1, default=str)
