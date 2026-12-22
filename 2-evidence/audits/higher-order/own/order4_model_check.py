#!/usr/bin/env python3
"""Independent check (audit-higher-order, own code) of the algebra of T2-order-four-condition in a
concrete BV antibracket model (same Alg class as bv_witness_check.py):
  1. With S0,S1,S2 satisfying the lower relations, any B18 (gh 0), A2 := -sB18 - b^3 O (so the
     order-three equation sB18 + A2 + b^3 O = 0 holds) and any A21 (gh 1):
        s R24 = s A21 + (S1, A2),   R24 = A21 + (S1,B18) + b^3 C,
     so sR24 = 0 iff the two-loop WZ identity s A21 + (S1,A2) = 0 holds.
  2. Ambiguity: R24(B18 + H) - R24(B18) = (S1,H); (S1,H) closed for closed H; exact for exact H = sK.
  3. Grade-8 Slavnov curvature from an explicit toy 'effective action' bookkeeping:
        K8/(q beta) = A21 + (S1,B18) + b^3 C + s B24   (coefficient of the cross term is 1).
  4. Central line: adjoin (u, u*) with u even, gh 1; Z = u. Then sZ = (S1,Z) = (S2,Z) = 0,
     M2' = M2 + beta Z keeps the order-three value and (P,M2') = 0 at every order, while
     1/2(P,P) + q M2' = q beta Z != 0 at order four, and Z is not in im s + (S1, ker s|gh0)
     within the finite monomial window (linear algebra).
"""
import random, sys
from fractions import Fraction as Fr
import sympy as sp
sys.path.insert(0, '.')
from bv_witness_check import Alg, is_zero

results = []
def rep(name, ok):
    results.append((name, bool(ok))); print(('PASS ' if ok else 'FAIL ') + name)

rng = random.Random(424)
A = Alg([('x', 0, 0), ('y', 0, 0), ('psi', 1, 0), ('c', 1, 1), ('xi', 0, 1), ('u', 0, 1)])
names = [v[0] for v in A.vars]
def mono(**kw):
    m = [0] * A.N
    for k, e in kw.items():
        m[names.index(k.replace('_s', '*'))] = e
    return tuple(m)
uidx, ustar = names.index('u'), names.index('u*')
def no_u(m):
    return m[uidx] == 0 and m[ustar] == 0
br = A.br
S0 = {mono(x_s=1, c=1): Fr(1)}
# closed S1 and S2 solving sS2 = -1/2 (S1,S1) in the u-free sector (as in bv_witness_check part C)
def lin_solve(monos, target):
    rows = {}
    cols = []
    for m in monos:
        img = br(S0, {m: Fr(1)})
        cols.append(img)
        for mm in img:
            rows.setdefault(mm, len(rows))
    for mm in (target or {}):
        rows.setdefault(mm, len(rows))
    M = sp.zeros(len(rows), len(monos))
    for j, img in enumerate(cols):
        for mm, c in img.items():
            M[rows[mm], j] = sp.Rational(c.numerator, c.denominator)
    b = sp.zeros(len(rows), 1)
    for mm, c in (target or {}).items():
        b[rows[mm], 0] = sp.Rational(c.numerator, c.denominator)
    return M, b
def vec_to_F(v, monos):
    F = {}
    for i in range(len(monos)):
        if v[i] != 0:
            n_, d_ = sp.fraction(sp.nsimplify(v[i]))
            F[monos[i]] = Fr(int(n_), int(d_))
    return F
mon0 = [m for m in A.monomials(3, 0) if no_u(m)]
M, _ = lin_solve(mon0, None)
ns = M.nullspace()
found = False
for attempt in range(60):
    v = sum((rng.randint(-2, 2) * w for w in ns), sp.zeros(len(mon0), 1))
    S1 = vec_to_F(v, mon0)
    if not S1:
        continue
    tgt = A.scale(br(S1, S1), Fr(-1, 2))
    if is_zero(tgt):
        continue
    mon2 = [m for m in A.monomials(5, 0) if no_u(m)]
    M2, b2 = lin_solve(mon2, tgt)
    try:
        sol, params = M2.gauss_jordan_solve(b2)
    except ValueError:
        continue
    sol = sol.subs({p: rng.randint(-1, 1) for p in params})
    S2 = vec_to_F(sol, mon2)
    O = br(S1, S2); C = A.scale(br(S2, S2), Fr(1, 2))
    if not is_zero(O) and not is_zero(C):
        found = True
        break
rep('model: S0,S1,S2 with lower relations, O != 0, C != 0', found)
rep('relations: sS1 = 0, sS2 = -1/2(S1,S1)', is_zero(br(S0, S1)) and is_zero(A.add(br(S0, S2), A.scale(br(S1, S1), Fr(1, 2)))))
b3 = Fr(27, 8)  # b = 3/2
s = lambda F: br(S0, F)
# 1. sR24 identity
mon_g0 = A.monomials(4, 0); mon_g1 = A.monomials(4, 1)
for trial in range(3):
    B18 = A.rand(mon_g0, 8, rng)
    A2 = A.add(s(B18), A.scale(O, b3), coeffs=[-1, -1])
    A21 = A.rand(mon_g1, 8, rng)
    rep('t%d order-three equation sB18 + A2 + b^3 O = 0 (by construction)' % trial,
        is_zero(A.add(s(B18), A2, A.scale(O, b3))))
    R24 = A.add(A21, br(S1, B18), A.scale(C, b3))
    lhs = s(R24)
    rhs = A.add(s(A21), br(S1, A2))
    rep('t%d sR24 = sA21 + (S1,A2) (signs exact)' % trial, is_zero(A.add(lhs, rhs, coeffs=[1, -1])))
    rep('t%d control: sR24 != sA21 - (S1,A2) (wrong sign detected)' % trial,
        not is_zero(A.add(lhs, s(A21), br(S1, A2), coeffs=[1, -1, 1])))
    # with A21 chosen to satisfy the WZ identity: A21 := A21_0 + X where sX = -(S1,A2) - sA21_0 -> take
    # A21 = -(S1,B18) - b^3 C + (closed), then sA21 + (S1,A2) = 0 automatically:
    A21wz = A.add(br(S1, B18), A.scale(C, b3), coeffs=[-1, -1])
    rep('t%d WZ-consistent A21 = -(S1,B18) - b^3 C: sA21 + (S1,A2) = 0 and R24 = 0' % trial,
        is_zero(A.add(s(A21wz), br(S1, A2))) and is_zero(A.add(A21wz, br(S1, B18), A.scale(C, b3))))
# 2. ambiguity
Mh, _ = lin_solve([m for m in A.monomials(3, 0)], None)
H = vec_to_F(sum((rng.randint(-2, 2) * w for w in Mh.nullspace()), sp.zeros(len(A.monomials(3, 0)), 1)), A.monomials(3, 0))
rep('ambiguity: H closed, nonzero', is_zero(s(H)) and not is_zero(H))
rep('ambiguity: s(S1,H) = 0 for closed H', is_zero(s(br(S1, H))))
K = A.rand(A.monomials(3, -1), 6, rng)
rep('ambiguity: (S1,sK) = -s(S1,K) (exact for exact H = sK)', is_zero(A.add(br(S1, s(K)), s(br(S1, K)))))
# 3. grade-8 curvature bookkeeping with explicit formal t-expansion (no loops except formal local pieces):
# Gamma = S0 + beta S1 + beta^2 S2 + q B18 + q beta B24, plus a formal two-loop 'breaking' entered as
# an additive curvature q A2 + q beta A21. 1/2(Gamma,Gamma) at q beta: (S1,B18) + sB24 + b^3 C (from beta^4 = q beta b^3)
B24 = A.rand(mon_g0, 6, rng)
B18 = A.rand(mon_g0, 6, rng)
# collect 1/2(Gamma,Gamma) by powers of beta with q = beta^3/b^3 and beta-power bookkeeping
terms = {0: S0, 1: S1, 2: S2, 3: A.scale(B18, 1 / b3), 4: A.scale(B24, 1 / b3)}  # q B18 = beta^3 B18 / b^3
half = {}
for i in terms:
    for j in terms:
        if i + j <= 4:
            half.setdefault(i + j, []).append(A.scale(br(terms[i], terms[j]), Fr(1, 2)))
half = {k_: A.add(*v) for k_, v in half.items()}
# beta^4 coefficient times b^3 = coefficient of q beta
k8 = A.scale(half[4], b3)
expect = A.add(br(S1, B18), s(B24), A.scale(C, b3))
rep('grade 8: 1/2(Gamma,Gamma)|_{q beta} = (S1,B18) + sB24 + b^3 C (cross term coefficient 1)', is_zero(A.add(k8, expect, coeffs=[1, -1])))
# 4. central line
Z = {mono(u=1): Fr(1)}
rep('Z = u: ghost number 1', A.gh_of(Z) == {1})
rep('sZ = (S1,Z) = (S2,Z) = 0', is_zero(s(Z)) and is_zero(br(S1, Z)) and is_zero(br(S2, Z)))
bb = Fr(3, 2)
M2 = {0: A.scale(O, -b3), 1: A.scale(C, -b3)}
M2p = {0: M2[0], 1: A.add(M2[1], Z)}
Sl = [S0, S1, S2]
ok = True
for kk in range(0, 5):
    tt = [br(Sl[i], M2p[kk - i]) for i in range(3) if 0 <= kk - i <= 1]
    if not is_zero(A.add(*tt)):
        ok = False
rep("(P, M2') = 0 at every order beta^0..beta^4", ok)
rep("order-three value unchanged: M2'_0 = -b^3 O", is_zero(A.add(M2p[0], A.scale(O, b3))))
# 1/2(P,P) + q M2' at beta^4: C + (1/b^3) * M2'_1 = C - C + Z/b^3 = Z/b^3 -> q beta Z
halfPP4 = A.scale(br(S2, S2), Fr(1, 2))
lhs4 = A.add(halfPP4, A.scale(M2p[1], 1 / b3))
rep("1/2(P,P) + q M2' at beta^4 = Z/b^3, i.e. q beta Z != 0 (order four violated)", is_zero(A.add(lhs4, A.scale(Z, 1 / b3), coeffs=[1, -1])) and not is_zero(lhs4))
# Z not in im s + (S1, ker s|gh0) within a window: span of s(gh -1 monomials deg<=5) and (S1, closed gh0 deg<=4)
gen = []
for m in A.monomials(5, -1):
    gen.append(s({m: Fr(1)}))
monc = A.monomials(4, 0)
Mc, _ = lin_solve(monc, None)
for w in Mc.nullspace():
    gen.append(br(S1, vec_to_F(w, monc)))
gen = [g for g in gen if g]
keys = {}
for g in gen + [Z]:
    for mm in g:
        keys.setdefault(mm, len(keys))
Mat = sp.zeros(len(keys), len(gen))
for j, g in enumerate(gen):
    for mm, c in g.items():
        Mat[keys[mm], j] = sp.Rational(c.numerator, c.denominator)
zv = sp.zeros(len(keys), 1)
for mm, c in Z.items():
    zv[keys[mm], 0] = sp.Rational(c.numerator, c.denominator)
r1 = Mat.rank(); r2 = Mat.row_join(zv).rank()
rep('Z not in im s + (S1, closed gh0) in the window (rank %d -> %d)' % (r1, r2), r2 == r1 + 1)
n = sum(1 for _, r in results if r)
print('\nSUMMARY: %d/%d checks passed' % (n, len(results)))
sys.exit(0 if n == len(results) else 1)
