#!/usr/bin/env python3
"""Independent recomputation (audit-higher-order, own code) of the four- and five-physical-field rigid
Cech checks of T2-order-four-screens at action weight W = 26, under B4's hypotheses AS STATED in
REPORT-B-0004 / NOTE-B-0004-1 / NOTE-B-0004-2 (release copy). B4's structural lemmas are inputs:
  four fields: overlap difference = K4 f(s,t), K4 of weight 8, f Laurent in s,t only, mass degree (W-8)/2;
  five fields: kernel line on Fl(2,3;5) of multidegree (L0+d-8, T0-d), d in {0,4,8},
     L0 + T0 = W (engineering degree), L0 - T0 = -2 + d/2 (B4 at W=20: L0 = 9+d/4, T0 = 11-d/4);
     Gram-divisor transport: forbidden (l, j) iff l > j, l = j mod 2, l in {0,1,2};
     target = S5-symmetric mass polynomials of degree (W-8)/2 modulo det G4 (mass degree 4);
     lift by the weight-8 Cayley contact, whose (G^4+G^2) empty-mask coefficient must be a unit.
Everything numerical below is recomputed with my own code (no import of the agent's or B4's code).
"""
import itertools, random, sys
from fractions import Fraction as Fr
import sympy as sp

results = []
def rep(name, ok):
    results.append((name, bool(ok))); print(('PASS ' if ok else 'FAIL ') + name)

# ---------------------------------------------------------------- four fields
def cech_two_chart(h, cap):
    """Homogeneous degree-h part of the Cech complex of k[s,t] for the cover D(s), D(t) of the punctured
    plane, truncated at exponents >= -cap. Returns (rows, rank, coker, kernel)."""
    rows = list(range(-cap, h + cap + 1))            # s^i t^(h-i) on D(st)
    colsA = [i for i in rows if h - i >= 0]          # sections on D(s): t-exponent >= 0
    colsB = [i for i in rows if i >= 0]              # sections on D(t): s-exponent >= 0
    M = sp.zeros(len(rows), len(colsA) + len(colsB))
    for c, i in enumerate(colsA):
        M[rows.index(i), c] = 1
    for c, i in enumerate(colsB):
        M[rows.index(i), len(colsA) + c] = -1
    r = M.rank()
    return len(rows), r, len(rows) - r, (len(colsA) + len(colsB)) - r

for W in (20, 26):
    h = (W - 8) // 2
    n, r, cok, ker = cech_two_chart(h, 36)
    print('   four fields W=%d: mass degree h=%d, rows %d, rank %d, cokernel %d, H0 (kernel) %d' % (W, h, n, r, cok, ker))
    rep('four fields W=%d: mass degree (W-8)/2 = %d' % (W, h), h == {20: 6, 26: 9}[W])
    rep('four fields W=%d: Cech map has full row rank %d/%d (zero cokernel) at cap 36' % (W, r, n), cok == 0)
    rep('four fields W=%d: H0 = h+1 = %d' % (W, h + 1), ker == h + 1)
# general: H1 of degree h is spanned by monomials with both exponents negative: count max(0,-h-1)
ok = True
for h in range(-8, 12):
    n, r, cok, ker = cech_two_chart(h, 12)
    if cok != max(0, -h - 1):
        ok = False
rep('four fields: Cech H1 in degree h has dimension max(0,-h-1) for h in [-8,11] (formula check)', ok)

# ---------------------------------------------------------------- five fields: flag twists + BWB
def flag_degrees(W, d):
    L0 = Fr(W - 2, 2) + Fr(d, 4)
    T0 = Fr(W + 2, 2) - Fr(d, 4)
    assert L0 + T0 == W and L0 - T0 == -2 + Fr(d, 2)
    return (L0 + d - 8, T0 - d)

for W in (20, 26):
    tw = {d: flag_degrees(W, d) for d in (0, 4, 8)}
    print('   five fields W=%d: flag twists %s' % (W, {d: (int(a), int(b)) for d, (a, b) in tw.items()}))
expected = {20: {0: (1, 11), 4: (6, 6), 8: (11, 1)}, 26: {0: (4, 14), 4: (9, 9), 8: (14, 4)}}
for W in (20, 26):
    rep('five fields W=%d: flag twists %s' % (W, expected[W]),
        all(flag_degrees(W, d) == expected[W][d] for d in (0, 4, 8)))

def bwb(lam):
    """Borel-Weil-Bott for GL5: returns (degree, dimension) of the unique nonzero cohomology or None."""
    rho = [4, 3, 2, 1, 0]
    mu = [a + b for a, b in zip(lam, rho)]
    if len(set(mu)) < len(mu):
        return None
    inv = sum(1 for i in range(5) for j in range(i + 1, 5) if mu[i] < mu[j])
    srt = sorted(mu, reverse=True)
    nu = [a - b for a, b in zip(srt, rho)]
    dim = Fr(1)
    for i in range(5):
        for j in range(i + 1, 5):
            dim *= Fr(nu[i] - nu[j] + j - i, j - i)
    return inv, int(dim)

for W in (20, 26):
    ok = True
    for d in (0, 4, 8):
        a, b = map(int, flag_degrees(W, d))
        for conv, lam in (('O(a,b) = detL*^a detT*^b', [a + b, a + b, b, 0, 0]),
                          ('dual convention', [0, 0, -b, -a - b, -a - b])):
            res = bwb(lam)
            deg = None if res is None else res[0]
            print('   W=%d d=%d (a,b)=(%d,%d) %-26s : cohomology %s' % (W, d, a, b, conv,
                  'none' if res is None else 'H^%d of dim %d' % res))
            if deg == 1:
                ok = False
    rep('five fields W=%d: H^1 = 0 on Fl(2,3;5) for all three twists (BWB, both sign conventions)' % W, ok)
# dimension of Fl(2,3;5) = 8 (number of positive roots outside the Levi) -- anti-dominant gives H^8
rep('Fl(2,3;5) has dimension 8', 4 * 5 // 2 - (1 + 0 + 1) == 8)

# ---------------------------------------------------------------- angular selection (W independent)
forb = [(l, j) for l in (0, 1, 2) for j in range(0, 6) if l > j and (l - j) % 2 == 0]
rep('Gram transport: forbidden (l, j) pairs = %s (only l=2 at j=0), independent of W' % forb, forb == [(2, 0)])

# ---------------------------------------------------------------- S5 Molien on the 5-dim Mandelstam rep
pairs = list(itertools.combinations(range(5), 2))
# basis of mass invariants modulo conservation: s_ij with sum_j s_ij = 0 for each i.
# Solve the 5 conservation relations for 5 of the 10 s_ij; use the cyclic adjacent ones as basis.
basis = [(0, 1), (1, 2), (2, 3), (3, 4), (0, 4)]
S = {p: sp.Symbol('s%d%d' % p) for p in pairs}
cons = [sum(S[tuple(sorted((i, j)))] for j in range(5) if j != i) for i in range(5)]
others = [p for p in pairs if p not in basis]
sol = sp.solve(cons, [S[p] for p in others], dict=True)[0]
expr = {p: (S[p] if p in basis else sol[S[p]]) for p in pairs}
bvars = [S[p] for p in basis]
def perm_matrix(g):
    M = sp.zeros(5, 5)
    for c, p in enumerate(basis):
        img = tuple(sorted((g[p[0]], g[p[1]])))
        e = sp.expand(expr[img])
        for r, v in enumerate(bvars):
            M[r, c] = e.coeff(v)
    return M
tt = sp.Symbol('t')
DEG = 10
series = [Fr(0)] * (DEG + 1)
for g in itertools.permutations(range(5)):
    M = perm_matrix(g)
    den = sp.expand((sp.eye(5) - tt * M).det())
    ser = sp.series(1 / den, tt, 0, DEG + 1).removeO()
    for dgr in range(DEG + 1):
        c = ser.coeff(tt, dgr)
        series[dgr] += Fr(int(sp.fraction(c)[0]), int(sp.fraction(c)[1]))
series = [x / 120 for x in series]
molien = [int(x) for x in series]
print('   S5 Molien series (explicit 5x5 matrices), degrees 0..%d: %s' % (DEG, molien))
rep('Molien degrees 0..9 = [1,0,1,1,2,2,5,4,8,9]', molien[:10] == [1, 0, 1, 1, 2, 2, 5, 4, 8, 9])
rep('five fields W=26: target = c[9] - c[5] = %d (seven scalar directions)' % (molien[9] - molien[5]), molien[9] - molien[5] == 7)
rep('five fields W=20 (B4): target = c[6] - c[2] = 4', molien[6] - molien[2] == 4)

# ---------------------------------------------------------------- direct rank on random kinematics mod p
PR = 2**31 - 1
rng = random.Random(1130)
def inv(a):
    return pow(a % PR, PR - 2, PR)
def kin4():
    """generic massless 5-point kinematics in 4D (spinor helicity), conserving, mod PR: s_ij = <ij>[ij]"""
    lam = [(rng.randrange(PR), rng.randrange(PR)) for _ in range(5)]
    # solve sum_i lam_i (x) lamt_i = 0 for lamt_3, lamt_4 given random lamt_0..2 (2x2 linear system per comp)
    lt = [(rng.randrange(PR), rng.randrange(PR)) for _ in range(3)]
    a, b = lam[3], lam[4]
    detab = (a[0] * b[1] - a[1] * b[0]) % PR
    res = []
    for comp in range(2):
        r = [(-sum(lam[i][row] * lt[i][comp] for i in range(3))) % PR for row in range(2)]
        # a*x + b*y = r  (vectors in 2D)
        xx = (r[0] * b[1] - r[1] * b[0]) * inv(detab) % PR
        yy = (a[0] * r[1] - a[1] * r[0]) * inv(detab) % PR
        res.append((xx, yy))
    lt.append((res[0][0], res[1][0])); lt.append((res[0][1], res[1][1]))
    s = {}
    for (i, j) in pairs:
        ang = (lam[i][0] * lam[j][1] - lam[i][1] * lam[j][0]) % PR
        sq = (lt[i][0] * lt[j][1] - lt[i][1] * lt[j][0]) % PR
        s[(i, j)] = ang * sq % PR
    for i in range(5):
        assert sum(s[tuple(sorted((i, j)))] for j in range(5) if j != i) % PR == 0
    return s
def kin3():
    """massless 5-point kinematics in 3D: p_i = c_i v_i v_i^T, v_i in F^2, sum p_i = 0; s_ij = c_i c_j (v_i^v_j)^2"""
    v = [(rng.randrange(PR), rng.randrange(PR)) for _ in range(5)]
    A = sp.Matrix([[[v[i][0] ** 2, v[i][0] * v[i][1], v[i][1] ** 2][r] for i in range(5)] for r in range(3)])
    # kernel mod PR via sympy over GF(p)
    from sympy.polys.matrices import DomainMatrix
    from sympy.polys.domains import GF
    dm = DomainMatrix.from_Matrix(A).convert_to(GF(PR))
    ns = dm.nullspace().to_Matrix()
    c = [0] * 5
    for row in range(ns.shape[0]):
        w = rng.randrange(1, PR)
        for i in range(5):
            c[i] = (c[i] + w * int(ns[row, i])) % PR
    s = {}
    for (i, j) in pairs:
        w = (v[i][0] * v[j][1] - v[i][1] * v[j][0]) % PR
        s[(i, j)] = c[i] * c[j] % PR * w % PR * w % PR
    for i in range(5):
        assert sum(s[tuple(sorted((i, j)))] for j in range(5) if j != i) % PR == 0
    return s
perms = list(itertools.permutations(range(5)))
def orbit_reps(d):
    seen = set(); reps = []
    for mono in itertools.combinations_with_replacement(range(10), d):
        key = tuple(sorted(mono))
        if key in seen:
            continue
        orb = set()
        for g in perms:
            img = tuple(sorted(pairs.index(tuple(sorted((g[pairs[q][0]], g[pairs[q][1]])))) for q in mono))
            orb.add(img)
        seen |= orb
        reps.append(key)
    return reps
def rank_mod(rows):
    rows = [r[:] for r in rows]
    rk = 0; ncol = len(rows[0]) if rows else 0
    for c in range(ncol):
        piv = None
        for r in range(rk, len(rows)):
            if rows[r][c] % PR:
                piv = r; break
        if piv is None:
            continue
        rows[rk], rows[piv] = rows[piv], rows[rk]
        iv = inv(rows[rk][c])
        rows[rk] = [x * iv % PR for x in rows[rk]]
        for r in range(len(rows)):
            if r != rk and rows[r][c] % PR:
                f = rows[r][c]
                rows[r] = [(x - f * y) % PR for x, y in zip(rows[r], rows[rk])]
        rk += 1
    return rk
def sym_rank(d, kin, npts):
    reps = orbit_reps(d)
    pts = [kin() for _ in range(npts)]
    vecs = []
    for pt in pts:
        sv = [pt[p] for p in pairs]
        row = []
        for mono in reps:
            tot = 0
            for g in perms:
                prod = 1
                for q in mono:
                    a, b = pairs[q]
                    prod = prod * sv[pairs.index(tuple(sorted((g[a], g[b]))))] % PR
                tot += prod
            row.append(tot % PR)
        vecs.append(row)
    return rank_mod(vecs), len(reps)
for d, exp4, exp3 in ((6, 5, 4), (9, 9, 7)):
    r4, nrep = sym_rank(d, kin4, 16)
    r3, _ = sym_rank(d, kin3, 16)
    print('   degree %d: %d monomial orbits; symmetric rank generic(4D) = %d, on 3D kinematics = %d' % (d, nrep, r4, r3))
    rep('degree %d: rank of S5-symmetric mass polynomials on generic 5-pt kinematics = %d' % (d, exp4), r4 == exp4)
    rep('degree %d: rank restricted to 3D kinematics (Gram corank one) = %d' % (d, exp3), r3 == exp3)
# det G4 vanishes on kin3 and not on kin4
def detG4(s):
    # Gram of p1..p4 (2 p_i.p_j = s_ij); det up to a constant
    M = sp.Matrix(4, 4, lambda i, j: 0 if i == j else s[tuple(sorted((i, j)))])
    return int(M.det()) % PR
rep('det G4 = 0 on 3D kinematics, != 0 on generic 4D kinematics', detG4(kin3()) == 0 and detG4(kin4()) != 0)

# ---------------------------------------------------------------- Cayley contact coefficient
# Four pairs of the 8-dimensional transverse space; omega = sum of 4 pair 2-forms. Pair states |0>,|1>.
# L = omega ^ . = sum sigma+_i ; Lambda = contraction = sum sigma-_i ; G = (L - Lambda)/2.
import numpy as np
from fractions import Fraction
def kron_list(ms):
    out = ms[0]
    for m in ms[1:]:
        out = np.kron(out, m)
    return out
sp_ = np.array([[0, 0], [1, 0]], dtype=object)  # |0> -> |1>  (column = input state)
sm_ = np.array([[0, 1], [0, 0]], dtype=object)
I2 = np.array([[1, 0], [0, 1]], dtype=object)
def site(op, i):
    return kron_list([op if k == i else I2 for k in range(4)])
L = sum(site(sp_, i) for i in range(4)); Lam = sum(site(sm_, i) for i in range(4))
G = (L - Lam) * Fraction(1, 2)
def idx(bits):
    return int(''.join(str(b) for b in bits), 2)
vac = np.array([Fraction(0)] * 16, dtype=object); vac[idx([0, 0, 0, 0])] = Fraction(1)
omega2_half = (L.dot(L.dot(vac))) * Fraction(1, 2)
G2 = G.dot(G); G4 = G2.dot(G2)
val = (G4.dot(omega2_half) + G2.dot(omega2_half))[idx([0, 0, 0, 0])]
print('   Cayley (omega^2/2) (G^4+G^2) empty-mask coefficient (own 4-site model):', val)
rep('Cayley contact: (G^4+G^2) empty-mask coefficient = -9 (nonzero unit)', val == -9)
# also with an alternative sign convention for the contraction (G' = (L + Lambda)/2): nonzero, sign flips
Gp = (L + Lam) * Fraction(1, 2); Gp2 = Gp.dot(Gp); Gp4 = Gp2.dot(Gp2)
valp = (Gp4.dot(omega2_half) + Gp2.dot(omega2_half))[idx([0, 0, 0, 0])]
print('   with G = (L+Lambda)/2 instead:', valp)
rep('Cayley coefficient nonzero under either contraction sign convention', val != 0 and valp != 0)
# (G^4+G^2) kills angular degree 0 and 1: J_y^2(J_y^2-1) vanishes on spin 0 and 1 -> check on the
# spin-0/1 components: apply to vectors orthogonal to the symmetric (spin-2) subspace of the pair space
# (in the 4-site model, total spin 2 = permutation-symmetric states). Check on random antisymmetrised vectors.
ok = True
for perm in [(0, 1), (2, 3), (1, 2)]:
    for basis_state in range(16):
        v = np.array([Fraction(0)] * 16, dtype=object); v[basis_state] = Fraction(1)
        bits = [int(c) for c in format(basis_state, '04b')]
        sw = bits[:]; sw[perm[0]], sw[perm[1]] = sw[perm[1]], sw[perm[0]]
        v[idx(sw)] -= Fraction(1)
        w = G4.dot(v) + G2.dot(v)
        # w must again be antisymmetric under the swap and lies in spin <= 1 isotypic part only if ...
    # direct check through Casimir: restrict to J^2 eigenspaces
J = [None, None, None]
sx = np.array([[0, Fraction(1, 2)], [Fraction(1, 2), 0]], dtype=object)
sz = np.array([[Fraction(-1, 2), 0], [0, Fraction(1, 2)]], dtype=object)
Jx = sum(site(sx, i) for i in range(4)); Jz = sum(site(sz, i) for i in range(4))
# G = (L - Lambda)/2 = i J_y with J_y = (L - Lambda)/(2i); so G^2 = -J_y^2 and J^2 = Jx^2 + Jy^2 + Jz^2 = Jx^2 - G^2 + Jz^2
C2 = Jx.dot(Jx) - G2 + Jz.dot(Jz)
M = sp.Matrix(16, 16, lambda i, j: sp.Rational(C2[i, j].numerator, C2[i, j].denominator))
Pol = sp.Matrix(16, 16, lambda i, j: sp.Rational((G4 + G2)[i, j].numerator, (G4 + G2)[i, j].denominator))
ok = True
for ev, mult, vecs in M.eigenvects():
    jj = sp.solve(sp.Symbol('j') * (sp.Symbol('j') + 1) - ev, sp.Symbol('j'))
    jv = max(jj)
    for v in vecs:
        if jv <= 1 and any(x != 0 for x in (Pol * v)):
            ok = False
rep('(G^4+G^2) annihilates the angular-degree 0 and 1 sectors (total pair-spin <= 1)', ok)

n = sum(1 for _, r in results if r)
print('\nSUMMARY: %d/%d checks passed' % (n, len(results)))
sys.exit(0 if n == len(results) else 1)
