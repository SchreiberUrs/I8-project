"""
00_counting.py -- weight counting for the 5D problem and for comparison theories (T1, T4, T5).

(1) Solutions (L, j) of  (D-2) L + w j = W :  a connected graph with L loops (Newton's constant has length
    dimension D-2) and total insertion order j of a deformation of relative length weight w.
    The 11D problem is D=11, w=6, W=18;  5D minimal supergravity with A ^ tr(R^R) is D=5, w=2, W=6.
(2) For which (D, w) does "two loops" meet "cubic order" with nothing else at that weight?
(3) Size bookkeeping: on-shell states, component counts, n-particle state counts.
(4) Two counts that identify the project's scalar residues R_D(a,b,c): the numbers of ordered positive triples
    with a+b+c = D+1 for odd D = 3..31 and D = 3..69 (quoted as 2,600 and 27,965 in paper 3, section 5.5).
"""
from fractions import Fraction
from math import comb


def solutions(D, w, W):
    return [(L, j) for L in range(0, W + 1) for j in range(0, W + 1) if (D - 2) * L + w * j == W]


print("(1) weight equation (D-2) L + w j = W")
cases = [
    ("11D CJS + C^I8/R^4            ", 11, 6, 18),
    ("5D minimal (8 Q) + A^tr(R^R)  ", 5, 2, 6),
    ("5D half-maximal (16 Q) + R^2  ", 5, 2, 6),
    ("5D maximal (32 Q) + R^4       ", 5, 6, 6),
    ("7D half-maximal + R^2         ", 7, 2, 10),
    ("7D maximal + R^4              ", 7, 6, 30),
    ("6D (1,0) + R^2 (one loop)     ", 6, 2, 4),
    ("10D N=1 + R^2 (one loop)      ", 10, 2, 8),
]
for name, D, w, W in cases:
    print("   %s D=%2d w=%d W=%2d :  (L,j) = %s" % (name, D, w, W, solutions(D, w, W)))

print("\n   5D: all weights W <= 6 with their sectors (w = 2):")
for W in range(0, 7):
    print("      W=%d : %s" % (W, solutions(5, 2, W)))
print("   -> at W = 6 exactly (0,3) and (2,0).  One loop (L=1) sits at odd weights 3, 5 and needs an insertion of")
print("      odd total weight; with w = 2 only, none exists.  An independent coupling of weight 1 or 3 would change this.")

print("\n(2) dimensions D and deformation weights w with (L,j) = (2,3) at the same weight and no other solution:")
for D in range(3, 12):
    for w in range(1, 13):
        W = 2 * (D - 2)
        sol = solutions(D, w, W)
        if (2, 0) in sol and (0, 3) in sol and len(sol) == 2:
            print("      D=%2d  w=%2d  W=%2d   %s" % (D, w, W, sol))
print("   (w = 2(D-2)/3 must be an integer: D = 5 with w = 2 [curvature squared], D = 8 with w = 4, D = 11 with w = 6 [R^4].)")

print("\n(3) sizes")
rows = [
    # name, D, bosonic on-shell, fermionic on-shell, gamma size, off-shell components (metric, form, gravitino)
    ("5D minimal  (g, psi^i, A)        ", 5, 5 + 3, 8, 4, (15, 5, 5 * 8)),
    ("5D half-max (g, 4 psi, 6 A, 4 chi, phi)", 5, 5 + 6 * 3 + 1, 4 * 4 + 4 * 2, 4, None),
    ("11D CJS     (g, psi, C)          ", 11, 44 + 84, 128, 32, (66, 165, 11 * 32)),
]
for name, D, nb, nf, gs, comp in rows:
    print("   %s on-shell %3d + %3d = %3d states; little group SO(%d); gamma matrices %dx%d%s"
          % (name, nb, nf, nb + nf, D - 2, gs, gs, "" if comp is None else "; field components (metric, form, gravitino) = %s" % (comp,)))
print("\n   n-particle state counts (products of one-particle multiplets):")
print("      n     16^n (5D minimal)     48^n (5D half-max)    256^n (11D)")
for n in (3, 4, 5, 6, 7, 8, 10, 11):
    print("      %-3d   %-20.3e  %-20.3e  %-.3e" % (n, 16.0 ** n, 48.0 ** n, 256.0 ** n))
print("   ratio 16^7/256^10 = %.2e ;  16^5/256^10 = %.2e" % (16.0 ** 7 / 256.0 ** 10, 16.0 ** 5 / 256.0 ** 10))

print("\n(4) ordered positive triples (a,b,c) with a+b+c = D+1, summed over odd D:")
for Dmax, quoted in ((31, 2600), (69, 27965)):
    tot = sum(comb(D, 2) for D in range(3, Dmax + 1, 2))
    print("      D = 3..%d : %d   (paper 3 quotes %d)  %s" % (Dmax, tot, quoted, "PASS" if tot == quoted else "FAIL"))
print("   unordered positive triples with a+b+c = D: D=11 -> %d (paper 3: ten sunset residues); D=5 -> %d"
      % (len({tuple(sorted((a, b, 11 - a - b))) for a in range(1, 10) for b in range(1, 11 - a)}),
         len({tuple(sorted((a, b, 5 - a - b))) for a in range(1, 4) for b in range(1, 5 - a)})))

print("\n(5) crude size proxies used in the forecast of REPORT-5d, section 5 (not measurements of any algorithm):")
print("    dense state count S^n, derivative placements C(n+m-1, m) for m derivatives on n legs, field components c^n")
print("    case                         legs n  derivs m   states^n     placements    components^n")
proxy = [
    ("11D, weight 18, ten fields  ", 10, 20, 256, 583),
    ("5D,  weight 6,  ten fields  ", 10, 8, 16, 60),
    ("5D,  weight 6,  seven fields", 7, 8, 16, 60),
    ("5D,  weight 6,  five fields ", 5, 8, 16, 60),
    ("5D half-max, weight 6, seven", 7, 8, 48, None),
]
ref = None
for name, n, m, S, c in proxy:
    st = float(S) ** n
    pl = comb(n + m - 1, m)
    cp = None if c is None else float(c) ** n
    if ref is None:
        ref = st
    print("    %s   %2d      %2d       %.2e     %-10d    %s      states ratio to 11D: %.1e"
          % (name, n, m, st, pl, "   -    " if cp is None else "%.2e" % cp, st / ref))
print("    theta-graph residue table: unordered index triples with a+b+c = D:  D=11 -> 10,  D=5 -> 2")
print("    antisymmetrizer at the rank threshold: D+1 slots: 12 (D=11), 6 (D=5);  gamma-matrix basis: 2^5 = 32 x 32 = 1024 (D=11), 4 x 4 = 16 (D=5)")
