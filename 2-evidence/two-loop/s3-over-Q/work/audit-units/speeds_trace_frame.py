#!/usr/bin/env python3
"""FOLLOWUP-001, item 1: speeds of the six stripping charges of Gate A2 (12) relative to the twisting charge
that defines the free twisted differential (background SUSY ghost r*1, i.e. the code charge q_1 = r Q_1).
Uses only the release's Clifford/charge primitives (I8/2-evidence/two-loop/gateA/A2-clifford-lab.py, read only,
loaded from its path; nothing is written there).  Driver written by the auditor.  Exact rationals, seconds."""
import importlib.util, sys, os, json
from fractions import Fraction as F
from itertools import permutations
path = os.path.join(os.environ["HOME"], "mnt", "nLab materials", "I8", "2-evidence", "two-loop", "gateA", "A2-clifford-lab.py")
sys.dont_write_bytecode = True
spec = importlib.util.spec_from_file_location("a2lab", path); lab = importlib.util.module_from_spec(spec); spec.loader.exec_module(lab)

R2 = F(-2)                       # code charges q = r Q with r^2 = -2 (GATE-A2 §5; A2-clifford-lab: "code-charge square is -2 times component-charge square")
PURE = {0: 1}                    # the pure spinor 1: the twisting charge (background SUSY ghost r*1, README-insertion-map)
NEG = [("Omega", {31: 1})] + [("iota_%d Omega" % i, lab.eps_contract(i)) for i in range(5)]   # the six charges of N_vol, Gate A2 (12)

def speed_component(p, eps, omit):
    """coefficient of the test three-form in r^2 {Q_pure, Q_eps} acting on it at momentum p (translation speed times p)"""
    transverse = [a for a in range(5) if a != omit][:3]
    vm = sum(1 << a for a in transverse)
    vac = (0, ({}, {vm: 1}))
    # the momentum must annihilate the test polarization (a physical transverse wave)
    assert all(not p.get(lab.dual(a), 0) and not p.get(a, 0) for a in transverse)
    anti = lab.state_sum((1, lab.charge(p, PURE, lab.charge(p, eps, vac))), (1, lab.charge(p, eps, lab.charge(p, PURE, vac))))
    return R2 * anti[1][1].get(vm, 0), anti

rows = {}
for name, eps in NEG:
    hol = [speed_component({a: 1}, eps, a)[0] for a in range(5)]          # holomorphic momenta e_a: expected 0
    anti_dir = [speed_component({5 + a: 1}, eps, a)[0] for a in range(5)]   # momentum f_a: derivative along b_a
    # real direction: null momentum t + e1 - f1/2, minus its e1 and f1 parts (the speed is linear in p)
    real = (speed_component({10: 1, 0: 1, 5: -F(1, 2)}, eps, 0)[0] - speed_component({0: 1}, eps, 0)[0]
            + F(1, 2) * speed_component({5: 1}, eps, 0)[0])
    rows[name] = {"holomorphic": [str(x) for x in hol], "b_1..b_5": [str(x) for x in anti_dir], "t": str(real)}
    print(name, "hol", hol, "b", anti_dir, "t", real)

# matrix C[n][j], j = (b1..b5, t), and its determinant (the volume of the six stripping translations in the unit-speed frame)
C = [[F(r) for r in rows[name]["b_1..b_5"]] + [F(rows[name]["t"])] for name, _ in NEG]
def det(M):
    M = [r[:] for r in M]; n = len(M); d = F(1)
    for c in range(n):
        piv = next((i for i in range(c, n) if M[i][c] != 0), None)
        if piv is None: return F(0)
        if piv != c: M[c], M[piv] = M[piv], M[c]; d = -d
        d *= M[c][c]
        for i in range(c + 1, n):
            f = M[i][c] / M[c][c]; M[i] = [x - f * y for x, y in zip(M[i], M[c])]
    return d
dC = det(C)
speeds = sorted({abs(x) for row in C for x in row if x})
print("nonzero |speeds|:", speeds, " |det C| =", abs(dC), " det C =", dC)
# control: the release's own edge read (GATE-A2 §8: 'pure charge and u_h have anticommutator -1/2 times b(h)')
c16, anti = lab.edge_bridge()
print("release edge_bridge:", c16, anti)
out = {"rows": rows, "abs_speeds": [str(s) for s in speeds], "det_C": str(dC), "abs_det_C": str(abs(dC)),
       "release_edge_bridge": [str(c16), repr(anti)]}
json.dump(out, open("speeds_trace_frame_out.json", "w"), indent=1)
