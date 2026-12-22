"""
11_polarizations.py -- S1: explicit polarization bases on L + L* + C e for momenta in the isotropic plane, written to
inputs/polarizations.json, with checks.

For h = x l1 + y l2 in L:  adapted spinors lambda^1 = c (1,0,0,0), lambda^2 = (0, y, -x, 0).
Vector polarizations eps^{ab} are the coefficients of  eps(zeta) = eps^{11} zeta_1^2 + 2 eps^{12} zeta_1 zeta_2 + eps^{22} zeta_2^2,
with eps(zeta) = r.F(u(zeta))/(p.r) in the gauge eps.r = 0 for the reference vector r = x l1* + y l2* (so p.r = x^2 + y^2).
Graviton: h(zeta) = eps(zeta) (x) eps(zeta) (quartic in zeta, 5 states).  Gravitino: psi(zeta) = eps(zeta) (x) u(zeta) (cubic, 4 states, twice).
"""
import json
import os
from onshell3 import *

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "inputs")
ok = True
data = {"basis": ["l1", "l2", "l1*", "l2*", "e"], "legs": []}
for i, h in enumerate(H):
    lam = LAM[i]
    r = [Fr(0), Fr(0), h[0], h[1], Fr(0)]
    def eps_of(z):
        u = [lam[A][0] * z[0] + lam[A][1] * z[1] for A in range(4)]
        return polarization(h, u, r)
    e11 = eps_of((1, 0)); e22 = eps_of((0, 1)); e1p2 = eps_of((1, 1))
    e12 = [(a - b - c) / 2 for a, b, c in zip(e1p2, e11, e22)]
    # checks: transversality, weights under the boost, completeness in the screen
    tv = all(dot(h, e) == 0 for e in (e11, e12, e22))
    wts = []
    for e in (e11, e12, e22):
        Be = mv(BV, e)
        # eigenvalue modulo the gauge direction h
        cand = [w for w in (1, 0, -1) if rank([[Be[m] - w * e[m] for m in range(5)], list(h)]) <= 1]
        wts.append(cand[0] if cand else None)
    gram = [[dot(a, b) for b in (e11, e12, e22)] for a in (e11, e12, e22)]
    nondeg = det(gram) != 0
    ok = ok and tv and wts == [1, 0, -1] and nondeg
    data["legs"].append({
        "h": [str(x) for x in h], "reference_r": [str(x) for x in r],
        "lambda": [[str(x) for x in row] for row in lam],
        "eps_11_weight_+1": [str(x) for x in e11], "eps_12_weight_0": [str(x) for x in e12], "eps_22_weight_-1": [str(x) for x in e22],
        "gram": [[str(x) for x in row] for row in gram]})
    print("leg %d: h = %s" % (i + 1, [str(x) for x in h[:2]]))
    print("   eps^{11} = %s  (boost weight +1, in L mod h)" % [str(x) for x in e11])
    print("   eps^{12} = %s  (weight 0, along e mod h)" % [str(x) for x in e12])
    print("   eps^{22} = %s  (weight -1, in Ann(h) mod gauge)" % [str(x) for x in e22])
    print("   transverse: %s; weights (+1, 0, -1) modulo the gauge direction: %s; Gram matrix nondegenerate: %s" % (tv, wts == [1, 0, -1], nondeg))
with open(os.path.join(OUT, "polarizations.json"), "w") as fh:
    json.dump(data, fh, indent=1)
print("wrote inputs/polarizations.json")
print("ALL CHECKS PASSED" if ok else "SOME CHECK FAILED")
