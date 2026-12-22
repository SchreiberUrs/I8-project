#!/usr/bin/env python3
"""Small exact feasibility checks for STRATEGY-REPORT.md (strategy agent B, I8 project).

Exact rational arithmetic only (fractions).  Runtime: well under a second.
Nothing here evaluates the two-loop anomaly; the checks are bookkeeping that
the report's top proposal relies on.

C1  Graph counting for a topological-holomorphic theory on R^{d'} x C^d with
    cubic vertices: the borderline ("anomaly") condition
        (d+d')V = (d+d'-1)E + (d+d') + 1,     E - V + 1 = L
    as quoted in work/two-loop-strategy/TWO-LOOP-PROOFS.md (6V = 5E + 7 for
    d'=1, d=5).  Result: V = (d+d'-1)L + 2 and, with cubic vertices only,
    n = 3V - 2E = (d+d'-3)L + 4 external legs.
C2  Valence law.  Release (order-three paper, sec. 'The extremal coefficient'):
    the order-j extremal tensor has m = 2j+3 legs, so the order-j obstruction
    cocycle has 2j+4 legs.  Weights: 6 per power of beta, 9 per loop.
    Check that 'legs - 4 = weight/3' holds on both sides, i.e. that the loop
    count 3L+4 and the classical count 2j+4 are one grading.
C3  Degree bookkeeping in the twisted model (degrees as recorded in
    loop/two-loop-D/outbox/REPORT-D-0003.md, item 3: beta -5, gamma -4, mu -1,
    nu 0; integration +6).  A local functional with a legs gamma ("form
    slots", three-form) and b legs mu ("vector slots", gravitino) has degree
    -4a - b + 6.  Derive: antibracket degree -1; with odd form count a the
    orders one, two, three sit in degrees = -2, -4, 0 (mod 6) at 5, 7, 9 legs
    and the order-three obstruction in degree = -1 (mod 6) at ten legs; an
    obstruction graph with j vertices J = gamma d gamma d gamma has degree
    -6j - 1.  So first and second order cannot meet a loop obstruction and
    third order can.  External content of the two-loop ten-leg graph with j
    vertices J: (11-2j) mu and (2j-1) gamma, i.e. form count a = 2j-1.
    The leading candidate tw(S1) = gamma c4(dd mu) (form count one) feeds the
    j = 1 component; the released fixture (nine three-forms, one
    vector-spinor: nine form slots, one vector slot) is the j = 5 component.
C4  The five theta shapes: unordered triples of path lengths with sum 13,
    each at most 6.
C5  Replay of the five scalar moments quoted in TWO-LOOP-PROOFS.md
    (1/633600, 1/1140480, 1/1330560, 1/3193344, 1/3991680) from the formula
    given there: (1/4) E_{Dir(1/2,1/2,1/2)}[prod x_a^(5-m_a)] prod 1/m_a!.
C7  One-loop content.  The one-loop effective vertex (form-degree condition
    one less than for the obstruction: 6V = 5E + 6) has V = E = 6 and six legs
    with cubic vertices; with j vertices J its content is (6-2j) mu and 2j
    gamma: even form count, degree -6j.  The one-loop obstruction (V = E = 7,
    seven legs) has content (7-2j) mu, 2j gamma.  So one-loop terms have even
    form count, the classical beta-terms and the two-loop terms odd.
C6  Moyal coefficients: {f,g}_M = (2/h) sin(h P/2) = P - h^2 P^3/24 + ...
    Ratios p2/p1^2 = 3/10 and p3/p1^3 = 3/70, i.e. p_n = (6 p_1)^n/(2n+1)!
    up to sign convention, as in the released exploratory note MOYAL.md.
"""
from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import factorial

ok = True
def check(name, cond, detail=""):
    global ok
    ok = ok and bool(cond)
    print(f"[{'PASS' if cond else 'FAIL'}] {name} {detail}")

# ---------- C1
def anomaly_graph(dp, d, L):
    D = d + dp
    # D*V = (D-1)*E + D + 1,  E = V + L - 1
    V = (D - 1) * L + 2
    E = V + L - 1
    assert D * V == (D - 1) * E + D + 1
    return V, E, 3 * V - 2 * E
V, E, n = anomaly_graph(1, 5, 2)
check("C1 R x C^5, two loops", (V, E, n) == (12, 13, 10), f"V={V} E={E} legs={n}")
V1, E1, n1 = anomaly_graph(1, 5, 1)
check("C1 R x C^5, one loop ", (V1, E1, n1) == (7, 7, 7), f"V={V1} E={E1} legs={n1}")
for L in range(1, 7):
    assert anomaly_graph(1, 5, L)[2] == 3 * L + 4
check("C1 legs = 3L+4 for L=1..6", True)
print("     (for comparison: R x C^2 gives", anomaly_graph(1, 2, 2), "; R x C^3 gives", anomaly_graph(1, 3, 2), ")")

# ---------- C2
def legs_classical(j):   # obstruction cocycle at order j
    return 2 * j + 4
good = True
for L in range(0, 5):
    for j in range(0, 8):
        w = 9 * L + 6 * j                  # relative weight
        if w % 3: good = False
        legs = 3 * L + 2 * j + 4
        if legs - 4 != w // 3: good = False
check("C2 legs-4 = weight/3 for all (L,j)", good)
check("C2 weight 18: (L,j)=(0,3) and (2,0) both at ten legs",
      legs_classical(3) == 10 and anomaly_graph(1, 5, 2)[2] == 10)

# ---------- C3
deg = {"beta": -5, "gamma": -4, "mu": -1, "nu": 0}
INT = 6
def dF(fields, extra=0):
    return sum(deg[f] for f in fields) + INT + extra
def dcont(a, b):                          # a gamma legs, b mu legs
    return -4 * a - b + INT
dbar = -dF(["gamma", "mu"])               # kinetic term has degree 0
check("C3 deg(dbar) = -1 from gamma dbar mu", dbar == -1)
check("C3 beta dbar nu has degree 0", dF(["beta", "nu"], dbar) == 0)
check("C3 mu mu d gamma has degree 0", dF(["mu", "mu", "gamma"]) == 0)
degJ = dF(["gamma"] * 3)
check("C3 deg J = -6", degJ == -6)
check("C3 deg of candidate tw(S1) = gamma c4(dd mu) is -2", dcont(1, 4) == -2)
# antibracket (F,G) = int dF/dgamma dG/dmu : deg = degF + degG - (deg gamma + deg mu + INT)
br = -(deg["gamma"] + deg["mu"] + INT)
check("C3 antibracket has degree -1", br == -1)
# residues mod 6 for odd form count a
r5 = {dcont(a, 5 - a) % 6 for a in (1, 3, 5)}
r7 = {dcont(a, 7 - a) % 6 for a in (1, 3, 5, 7)}
r9 = {dcont(a, 9 - a) % 6 for a in (1, 3, 5, 7, 9)}
r10 = {dcont(a, 10 - a) % 6 for a in (1, 3, 5, 7, 9)}
check("C3 odd form count: S1 (5 legs) = -2, S2 (7 legs) = -4, S3 (9 legs) = 0, O (10 legs) = -1 (mod 6)",
      (r5, r7, r9, r10) == ({(-2) % 6}, {(-4) % 6}, {0}, {(-1) % 6}))
# brackets respect the bookkeeping: (S1,S1) -> S2 ; (S1,S2) -> O
check("C3 leading components: deg S2 = 2 deg S1 = -4, deg O = -7",
      (2 * dcont(1, 4), dcont(1, 4) + dcont(1, 6) + br) == (dcont(1, 6), dcont(1, 9)) == (-4, -7))
# loop graphs: propagator contraction has degree 0 (a tree of degree-0 vertices has degree 0),
# so an obstruction with j vertices J has degree -6j - 1
anom = {j: degJ * j + br for j in range(0, 6)}
V, E = 12, 13
content = {}
for j in range(0, 7):
    g = 3 * j + (V - j) * 1 - E           # gamma legs: 3 per J, 1 per BF cubic; minus propagators
    m = 2 * (V - j) - E                   # mu legs: 2 per BF cubic
    if g >= 0 and m >= 0: content[j] = (m, g)
check("C3 external (mu,gamma) content (11-2j, 2j-1), 1<=j<=5",
      content == {j: (11 - 2 * j, 2 * j - 1) for j in range(1, 6)}, str(content))
check("C3 degree of the j-component equals degree of content (form count 2j-1)",
      all(anom[j] == dcont(content[j][1], content[j][0]) for j in content), str(anom))
check("C3 first/second order never meet an obstruction degree; third order does",
      all((d % 6) != (-1) % 6 for d in (-2, -4, -3, -5)) and (-7) % 6 == (-1) % 6)
check("C3 leading c4 candidate feeds j=1 (content 9 mu, 1 gamma)", content[1] == (9, 1))
check("C3 released fixture (9 form slots, 1 vector slot) is j=5, degree -31",
      content[5] == (1, 9) and anom[5] == -31)

# ---------- C4
shapes = [t for t in combinations_with_replacement(range(1, 7), 3) if sum(t) == 13]
check("C4 five theta shapes", shapes == [(1, 6, 6), (2, 5, 6), (3, 4, 6), (3, 5, 5), (4, 4, 5)], str(shapes))

# ---------- C5
def poch(a, k):
    r = F(1)
    for i in range(k): r *= (a + i)
    return r
def moment(shape):
    m = [l - 1 for l in shape]
    ex = [5 - mi for mi in m]
    Ex = F(1)
    for e in ex: Ex *= poch(F(1, 2), e)
    Ex /= poch(F(3, 2), sum(ex))
    vol = F(1)
    for mi in m: vol /= factorial(mi)
    return F(1, 4) * Ex * vol
quoted = [F(1, 633600), F(1, 1140480), F(1, 1330560), F(1, 3193344), F(1, 3991680)]
got = [moment(s) for s in shapes]
check("C5 scalar theta moments reproduce the quoted values", got == quoted, str([str(g) for g in got]))

# ---------- C6
def sin_coeff(n):        # coefficient of P^(2n+1) in (2/h) sin(hP/2), in units h=1
    return F((-1) ** n, factorial(2 * n + 1) * 2 ** (2 * n))
p1, p2, p3 = sin_coeff(1), sin_coeff(2), sin_coeff(3)
check("C6 p2/p1^2 = 3/10", p2 / p1 ** 2 == F(3, 10))
check("C6 |p3/p1^3| = 3/70", abs(p3 / p1 ** 3) == F(3, 70))
check("C6 10 p2 = 3 p1^2 and 7 |p3| = |p1| p2", 10 * p2 == 3 * p1 ** 2 and 7 * abs(p3) == abs(p1) * p2)
check("C6 3/10 = (3!)^2/5!", F(factorial(3) ** 2, factorial(5)) == F(3, 10))

# ---------- C7
def content(V, E, j):
    return (2 * (V - j) - E, 3 * j + (V - j) - E)       # (mu legs, gamma legs)
V, E = 6, 6                                            # 6V = 5E + 6, one loop
check("C7 one-loop vertex: 6V = 5E + 6, six legs", 6 * V == 5 * E + 6 and 3 * V - 2 * E == 6)
c1 = {j: content(V, E, j) for j in range(0, 4)}
check("C7 one-loop vertex content (6-2j mu, 2j gamma), degree -6j",
      all(c1[j] == (6 - 2 * j, 2 * j) and dcont(c1[j][1], c1[j][0]) == -6 * j for j in c1), str(c1))
c1a = {j: content(7, 7, j) for j in range(0, 4)}
check("C7 one-loop obstruction content (7-2j mu, 2j gamma), degree -6j-1",
      all(c1a[j] == (7 - 2 * j, 2 * j) and dcont(c1a[j][1], c1a[j][0]) == -6 * j - 1 for j in c1a), str(c1a))
V2, E2 = 11, 12                                        # 6V = 5E + 6, two loops
check("C7 two-loop vertex: nine legs, odd form count 2j-1",
      6 * V2 == 5 * E2 + 6 and 3 * V2 - 2 * E2 == 9 and
      all(content(V2, E2, j) == (10 - 2 * j, 2 * j - 1) for j in range(1, 6)))

print("ALL PASS" if ok else "SOME CHECK FAILED")
