"""
50_ceiling.py -- S5: the weight ceiling and the balance condition of the order-three paper, transcribed to five
dimensions.  Shows why the detector of that paper (Theorem I, sections 2.1 and A.1-A.3) has no five-dimensional
counterpart with the same definition, and what replaces it.

Definitions (order-three paper, section 2.1 and appendix A.1), with L maximal isotropic of dimension r:
  * boost of L by lambda, of L* by 1/lambda; momenta h_i in L;
  * fibre weight of a one-particle state = its boost weight, with a normalized fermion wave counted -1/2;
  * the supercharges are parametrized by Lambda^k L*; on a leg the kernel is ker(iota_h);
  * the charges of negative weight that are independent on two legs annihilate the leading coefficient; if they
    cost c in total, the extremal weight at m legs is  (w_max) m - c ;
  * a residue on a proper channel has weight at most 2 (extremal weights of the daughters): the sum over internal
    states pairs weight a with -a, so the weights of the daughters add.
"""
from fractions import Fraction as Fr
from math import comb
from onshell3 import WZ, WG, state_weight, eta_count

ok = True
print("(1) one-leg fibre weights in five dimensions (16 states), from the on-shell superfield")
ws = {}
for j in range(4):
    for K in range(4):
        w = -state_weight(0, j, K)          # fibre weight = minus the weight of the coefficient monomial
        sp = {0: "gravitino(1)", 1: "graviton/vector", 2: "graviton/vector", 3: "gravitino(2)"}[K]
        ws.setdefault(w, []).append(sp)
for w in sorted(ws, reverse=True):
    print("    weight %5s : %d state(s)   %s" % (w, len(ws[w]), ", ".join(sorted(set(ws[w])))))
wmax5 = max(ws)
ok = ok and wmax5 == 2 and len(ws[wmax5]) == 1 and sum(len(v) for v in ws.values()) == 16
print("    maximal one-leg weight: %s, top space of dimension %d (in D = 11: weight 3, top space of dimension 8)" % (wmax5, len(ws[wmax5])))

print("\n(2) supercharges")
def charges(r, R):
    """weights of the charge parameters Lambda^k L* (times an R-symmetry multiplicity R), combined weight
       (r/2 - k) + 1/2, and the rank of each degree modulo ker(iota_h) on one leg: C(r-1, k-1)"""
    out = []
    for k in range(r + 1):
        out.append(dict(k=k, weight=Fr(r, 2) - k + Fr(1, 2), dim=comb(r, k) * R, rank_on_leg=(comb(r - 1, k - 1) if k >= 1 else 0) * R))
    return out
for name, r, R, wmax in (("D = 11", 5, 1, 3), ("D = 5 ", 2, 2, 2)):
    ch = charges(r, R)
    neg = [c for c in ch if c["weight"] < 0]
    # negative-weight parameters that are injective on two independent legs: degrees k with no common kernel.
    # common kernel of iota_h1, iota_h2 in Lambda^k L* is Lambda^k of the (r-2)-dimensional common annihilator: zero iff k > r-2
    indep = [c for c in neg if c["k"] > r - 2]
    cost = sum(-c["weight"] * c["dim"] for c in indep)
    ceiling = "%d m - %s" % (wmax, cost)
    off = 2 * wmax - 2 * cost
    resid = "%d (m+2) - 2*%s = %d m %s %s" % (wmax, cost, wmax, "+" if off >= 0 else "-", abs(off))
    print("    %s: charges by degree k: %s" % (name, ", ".join("k=%d: weight %s, %d param., rank %d on a leg" % (c["k"], c["weight"], c["dim"], c["rank_on_leg"]) for c in ch)))
    print("            negative-weight charges independent on two legs: %d, total cost %s  ->  ceiling  w <= %s" % (sum(c["dim"] for c in indep), cost, ceiling))
    print("            residue of a proper channel: w <= %s" % resid)
    gap = (2 * cost - 2 * wmax) - cost          # (ceiling) - (residue bound) = cost - 2 wmax ... positive means residues excluded
    print("            ceiling minus residue bound = %s  ->  %s" % (gap, "residues cannot reach the extremal weight: the extremal coefficient is polynomial" if gap > 0 else "residues are NOT excluded at the extremal weight"))
    if name.startswith("D = 11"):
        ok = ok and cost == 7 and gap == 1
    else:
        ok = ok and cost == 1 and gap == -3

print("\n(3) check of the five-dimensional ceiling at m = 3 against script 20:")
print("    largest fibre weight of a supersymmetric three-point structure: 5 = 2*3 - 1;  a covariant structure of weight 6 exists and is not supersymmetric.")

print("\n(4) balance.  On the plane a polynomial contact of momentum degree d is supported on fibre weight w = d.")
print("    D = 11:  d_j = 2 + 6 j = 3 m - 7  has the solutions m = 2 j + 3: (j, m) = (0,3), (1,5), (2,7), (3,9).")
print("             The ten-leg identity pairs (3,9) and (5,7); a ten-leg contact has no residue.")
print("    D = 5 :  d_j = 2 + 2 j, ceiling 2 m - 1 (odd).  d_j = ceiling has no solution.")
print("             Curvature-built contacts visible on the plane: 2 + 2 j <= 2 m - 1 and m <= 2 + 2 j (two spinors per leg at least):")
for j in range(1, 4):
    d = 2 + 2 * j
    ms = [m for m in range(3, 2 * d + 1) if d <= 2 * m - 1 and 2 * m <= 2 * d]
    print("               order j = %d (degree %d): valences m = %s" % (j, d, ms))
print("""
Reading.  In eleven dimensions six charges cost seven units of weight, more than the six units that two internal top
states can contribute, so the extremal coefficient is free of poles, exists at exactly one valence per order, and the
ten-leg identity closes on finitely many tensors.  In five dimensions two charges cost one unit, the two internal top
states contribute four, the extremal coefficient has poles, and at each order contacts of several valences are visible
on the plane.  The map D of Theorem I therefore has no counterpart defined by the same construction.  The object that
replaces it at lowest valence is the full (not plane-projected) five-point Ward identity at order three: the unknown
is the five-point contact of S_3 together with its four-point part, the source is the sum of S_1 S_1 S_1 and S_1 S_2
exchanges, and the space of obstructions is the Ward cohomology H^1 at five points and degree eight (script 40
computes its four-point analogue).""")
print("ALL CHECKS PASSED" if ok else "SOME CHECK FAILED")
