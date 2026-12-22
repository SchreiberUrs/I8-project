"""Negative controls for the Wick rule of test C.
The five upper faces carry the densities f_m = (-1)^(m-1) * g * T_m with ONE function g of fixed sign (toy11_form.py).
The total is the integral of a single-signed density over the section {max T = 1}, so the five face signs s(m)
must satisfy s(m) * (-1)^(m-1) = const.  The honest rule (p-contractions first, K last) does.  Controls:
 (1) K contracted FIRST (Delta applied before the propagators);  (2) kernels inserted at the BACK of the word;
 (3) no reordering of the p-kernels into reference order.
"""
import json
from engine import honest_sign
M, G = 1, 0
word = [("L.M1", M), ("L.M2", M), ("L.G", G), ("B.M1", M), ("B.Mx", M), ("B.G", G),
        ("C.M1", M), ("C.M2", M), ("C.Gx", G), ("R.G1", G), ("R.G2", G), ("R.G3", G)]
edges = [("R.G1", "L.M1"), ("B.G", "L.M2"), ("R.G2", "B.M1"), ("L.G", "C.M1"), ("R.G3", "C.M2")]

def rule(word, edges, m, k_first=False, back=False, reorder=True):
    w = list(word); sign = 1
    order = [e for e in range(5) if e != m]
    order = [m] + order if k_first else order + [m]
    for e in order:
        g, mm = edges[e]
        for name in (mm, g):
            j = [x[0] for x in w].index(name)
            before = sum(x[1] for x in w[:j]); par = w[j][1]
            if back:
                after = sum(x[1] for x in w[j + 1:])
                if (par * after) % 2: sign = -sign
            else:
                if (par * before) % 2: sign = -sign
            w.pop(j)
        tok = (("ker", e), 0 if e == m else 1)
        if back: w.append(tok)
        else: w.insert(0, tok)
    if reorder:
        seq = [x[0][1] for x in w if isinstance(x[0], tuple) and x[1] == 1]
        inv = sum(1 for i in range(len(seq)) for j in range(i + 1, len(seq)) if seq[i] > seq[j])
        if inv % 2: sign = -sign
    return sign
out = {}
for name, kw in [("honest (p first, K last, front)", {}), ("control 1: K first", {"k_first": True}),
                 ("control 2: kernels at the back", {"back": True}), ("control 3: no reordering of p-kernels", {"reorder": False})]:
    s = [rule(word, edges, m, **kw) for m in range(5)]
    coh = [s[m] * (-1) ** m for m in range(5)]
    print(f"{name:42s} s(m) = {s}   s(m)*(-1)^(m-1) = {coh}   coherent: {len(set(coh)) == 1}")
    out[name] = {"s": s, "coherent": len(set(coh)) == 1}
assert [rule(word, edges, m) for m in range(5)] == [honest_sign(word, edges, m)[0] for m in range(5)]
json.dump(out, open("../toy11_ctrl.json", "w"), indent=1)

# front against back placement of the kernels: loop and trees with an odd number of external odd legs flip together
def tree_rule(word, edge, back):
    w = list(word); sign = 1
    g, mm = edge
    for name in (mm, g):
        j = [x[0] for x in w].index(name); par = w[j][1]
        cnt = sum(x[1] for x in (w[j + 1:] if back else w[:j]))
        if (par * cnt) % 2: sign = -sign
        w.pop(j)
    return sign
trees = [("BF-J tree (1 external odd leg)", [("1.M1", M), ("1.M2", M), ("1.G", G), ("2.G1", G), ("2.G2", G), ("2.G3", G)], ("2.G2", "1.M1")),
         ("BF-BF tree (3 external odd legs)", [("1.M1", M), ("1.M2", M), ("1.G", G), ("2.M1", M), ("2.M2", M), ("2.G", G)], ("1.G", "2.M1")),
         ("BF-BF tree, other slot", [("1.M1", M), ("1.M2", M), ("1.G", G), ("2.M1", M), ("2.M2", M), ("2.G", G)], ("2.G", "1.M2"))]
loop_ratio = rule(word, edges, 0, back=True) * rule(word, edges, 0)
out["front_vs_back"] = {"loop (1 external odd leg)": loop_ratio}
print("back/front, loop with one external odd leg:", loop_ratio)
for name, wd, ed in trees:
    r = tree_rule(wd, ed, True) * tree_rule(wd, ed, False)
    out["front_vs_back"][name] = r
    print("back/front,", name + ":", r)
json.dump(out, open("../toy11_ctrl.json", "w"), indent=1)
