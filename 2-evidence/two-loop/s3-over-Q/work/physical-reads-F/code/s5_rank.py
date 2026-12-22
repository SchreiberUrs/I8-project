"""Stage 8 §5, own implementation from the text: values of all allowed quartic primitives on the two-metric merged
terms, projected to degree two in each momentum; rank of their span, and rank after adjoining T22 = detZ*P22, T4 = detZ*P4."""
from itertools import product, combinations, permutations
from fractions import Fraction as Fr
import sys
VARS = [(a, b) for a in range(4) for b in range(4) if a != b]
VI = {ab: n for n, ab in enumerate(VARS)}
def zf(a, b): return {} if a == b else {VI[(a, b)]: 1}
def lin_add(*fs):
    out = {}
    for c, f in fs:
        for k, v in f.items(): out[k] = out.get(k, 0) + c * v
    return {k: v for k, v in out.items() if v}
def tdeg(e):
    d = [0] * 4
    for n, x in enumerate(e):
        if x: d[VARS[n][1]] += x
    return d
def pmul(P, f):
    out = {}
    for e, c in P.items():
        for n, v in f.items():
            e2 = list(e); e2[n] += 1
            if tdeg(e2)[VARS[n][1]] > 2: continue
            e2 = tuple(e2); out[e2] = out.get(e2, 0) + c * v
    return {k: v for k, v in out.items() if v}
def padd(A, B, c=1):
    out = dict(A)
    for k, v in B.items(): out[k] = out.get(k, 0) + c * v
    return {k: v for k, v in out.items() if v}
ONE = {tuple([0] * 12): 1}
def xdot(a, cov):            # cov: list of momentum labels
    return lin_add(*[(1, zf(a, b)) for b in cov])
def project(P): return {e: c for e, c in P.items() if tdeg(e) == [2, 2, 2, 2]}
def Qc(assign):
    tot = {}
    for i, j in combinations(range(4), 2):
        k0, m0 = [a for a in range(4) if a not in (i, j)]
        for k, m in ((k0, m0), (m0, k0)):
            cov = {'U': [i, j], 'V': [k], 'W': [m]}
            c = [cov[s] for s in assign]
            ydot = lin_add(*[(1, f) for f in []])
            # y.c0 = Z_ij (x_j.c0) - Z_ji (x_i.c0)
            yA = pmul(pmul(ONE, zf(i, j)), xdot(j, c[0])); yB = pmul(pmul(ONE, zf(j, i)), xdot(i, c[0]))
            ypoly = padd(yA, yB, -1)
            if not ypoly: continue
            rest = pmul(pmul(pmul(pmul(ONE, xdot(k, c[3])), xdot(k, c[4])), xdot(m, c[5])), xdot(m, c[6]))
            s1 = pmul(pmul(ONE, xdot(i, c[1])), xdot(j, c[2])); s2 = pmul(pmul(ONE, xdot(j, c[1])), xdot(i, c[2]))
            spec = padd(s1, s2, -1)
            term = {}
            for e1, v1 in ypoly.items():
                for e2, v2 in spec.items():
                    for e3, v3 in rest.items():
                        e = tuple(a + b + cc for a, b, cc in zip(e1, e2, e3))
                        term[e] = term.get(e, 0) + v1 * v2 * v3
            tot = padd(tot, term)
    return project(tot)
polys = {}
for assign in product('UVW', repeat=7):
    q = Qc(assign)
    if q: polys[assign] = q
print('nonzero projected primitive values:', len(polys), 'of', 3 ** 7, flush=True)
# T22, T4
def perm_poly(sig):
    P = ONE
    for i in range(4): P = pmul(P, zf(i, sig[i]))
    return P
der = [s for s in permutations(range(4)) if all(s[i] != i for i in range(4))]
def is4cycle(s): return len({s[0], s[s[0]], s[s[s[0]]]}) == 3
P22 = {}; P4 = {}
for s in der:
    if is4cycle(s): P4 = padd(P4, perm_poly(s))
    else: P22 = padd(P22, perm_poly(s))
detZ = padd(P22, P4, -1)
def full_mul(A, B):
    out = {}
    for e1, v1 in A.items():
        for e2, v2 in B.items():
            e = tuple(a + b for a, b in zip(e1, e2)); out[e] = out.get(e, 0) + v1 * v2
    return {k: v for k, v in out.items() if v}
T22 = full_mul(detZ, P22); T4 = full_mul(detZ, P4)
assert project(T22) == T22 and project(T4) == T4
# exact rank over Q
def rank(rows):
    mons = sorted({e for r in rows for e in r}); idx = {e: n for n, e in enumerate(mons)}
    M = [{idx[e]: Fr(v) for e, v in r.items()} for r in rows]
    piv = {}; rk = 0
    for v in M:
        v = dict(v)
        while v:
            c = min(v)
            if c in piv:
                pv = piv[c]; f = v[c] / pv[c]
                for k, x in pv.items():
                    y = v.get(k, 0) - f * x
                    if y: v[k] = y
                    else: v.pop(k, None)
            else:
                piv[c] = v; rk += 1; break
    return rk, piv, idx
uniq = []
seen = set()
for q in polys.values():
    key = tuple(sorted(q.items()))
    if key not in seen: seen.add(key); uniq.append(q)
r1, piv, idx = rank(uniq)
r2, _, _ = rank(uniq + [T22, T4])
print('distinct nonzero values:', len(uniq), '| rank of primitive span:', r1, '| rank with T22, T4 adjoined:', r2, flush=True)
phys = padd({k: -8 * v for k, v in T22.items()}, T4, 8)     # file convention -8 (detZ)^2
r3, _, _ = rank(uniq + [phys]); print('rank with the physical read -8(detZ)^2 adjoined:', r3)
