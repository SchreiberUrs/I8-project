"""FOLLOWUP-004 item 6 (and 5): stage 8 §5 detector rank and CE exclusion, own construction.
Polynomials in Z_ab = x_a . h_b (a != b, labels 0..3) as dicts exponent-tuple -> Fraction."""
from fractions import Fraction as F
from itertools import product, permutations, combinations
import random, sys
VARS = [(a, b) for a in range(4) for b in range(4) if a != b]; VI = {v: i for i, v in enumerate(VARS)}
def var(a, b):
    if a == b: return {}
    e = [0]*12; e[VI[(a, b)]] = 1; return {tuple(e): F(1)}
def padd(P, Q, c=1):
    R = dict(P)
    for k, v in Q.items():
        R[k] = R.get(k, 0) + c*v
        if not R[k]: del R[k]
    return R
def hdeg(e):   # degree in each momentum h_b
    d = [0]*4
    for i, n in enumerate(e): d[VARS[i][1]] += n
    return d
def pmul(P, Q, cap=True):
    R = {}
    for k1, v1 in P.items():
        for k2, v2 in Q.items():
            k = tuple(a+b for a, b in zip(k1, k2))
            if cap and max(hdeg(k)) > 2: continue
            R[k] = R.get(k, 0) + v1*v2
    return {k: v for k, v in R.items() if v}
def cov_dot(cov, a, i, j, k, m):   # covector . x_a
    if cov == 'U': return padd(var(a, i), var(a, j))
    if cov == 'V': return var(a, k)
    return var(a, m)
def term(f, i, j, k, m):
    # position 1: merged vector Z_ij x_j - Z_ji x_i
    p1 = padd(pmul(var(i, j), cov_dot(f[0], j, i, j, k, m)), pmul(var(j, i), cov_dot(f[0], i, i, j, k, m)), -1)
    tot = {}
    for s, (s2, s3) in ((1, (i, j)), (-1, (j, i))):
        P = p1
        for pos, vec in ((1, s2), (2, s3), (3, k), (4, k), (5, m), (6, m)):
            P = pmul(P, cov_dot(f[pos], vec, i, j, k, m))
            if not P: break
        tot = padd(tot, P, s)
    return tot
def assignment_poly(f):
    tot = {}
    for i, j in combinations(range(4), 2):
        rest = [q for q in range(4) if q not in (i, j)]
        for k, m in (tuple(rest), tuple(rest[::-1])):
            tot = padd(tot, term(f, i, j, k, m))
    return {e: v for e, v in tot.items() if hdeg(e) == [2, 2, 2, 2]}
def detZ():
    tot = {}
    for perm in permutations(range(4)):
        if any(perm[i] == i for i in range(4)): continue
        P = {tuple([0]*12): F(1)}
        for i in range(4): P = pmul(P, var(i, perm[i]), cap=False)
        s = 1
        for a in range(4):
            for b in range(a+1, 4):
                if perm[a] > perm[b]: s = -s
        tot = padd(tot, P, s)
    return tot
def Pcyc(kind):
    tot = {}
    for perm in permutations(range(4)):
        if any(perm[i] == i for i in range(4)): continue
        two = all(perm[perm[i]] == i for i in range(4))
        if (kind == '22') != two: continue
        P = {tuple([0]*12): F(1)}
        for i in range(4): P = pmul(P, var(i, perm[i]), cap=False)
        tot = padd(tot, P)
    return tot
def rank(rows):
    rows = [dict(r) for r in rows if r]; piv = {}; r = 0
    for row in rows:
        v = dict(row)
        while v:
            k = max(v)
            if k not in piv: break
            c = v[k]; v = padd(v, piv[k], -c)
        if v:
            k = max(v); c = v[k]; piv[k] = {kk: x/c for kk, x in v.items()}; r += 1
    return r, piv
def reduce(v, piv):
    """full normal form: eliminate every pivot key, scanning keys in descending order"""
    v = dict(v); done = set()
    while True:
        cand = [k for k in v if k in piv]
        if not cand: return v
        k = max(cand); v = padd(v, piv[k], -v[k])

if __name__ == '__main__':
    polys = []; nz = 0
    for f in product('UVW', repeat=7):
        P = assignment_poly(f)
        if P: nz += 1; polys.append(P)
    r, piv = rank(polys)
    dZ = detZ(); T22 = pmul(dZ, Pcyc('22'), cap=False); T4 = pmul(dZ, Pcyc('4'), cap=False)
    print('assignments 2187, nonzero after projection:', nz, '; rank of the primitive list:', r)
    r5, piv5 = rank(polys + [T22, T4]); print('rank after adjoining T22, T4:', r5)
    seed = padd(T22, T4, -1); detsq = pmul(dZ, dZ, cap=False)
    print('check T22 - T4 == (det Z)^2:', seed == detsq)
    phys = {k: -8*v for k, v in detsq.items()}
    # unique (a,b) with phys - a T22 - b T4 in span(list)?  solve on the quotient
    rT22, rT4, rph = reduce(T22, piv), reduce(T4, piv), reduce(phys, piv)
    keys = sorted(set(rT22) | set(rT4) | set(rph))
    import itertools
    sol = None
    for k1, k2 in itertools.combinations(keys, 2):
        M = [[rT22.get(k1, 0), rT4.get(k1, 0)], [rT22.get(k2, 0), rT4.get(k2, 0)]]
        d = M[0][0]*M[1][1] - M[0][1]*M[1][0]
        if d:
            a = (rph.get(k1, 0)*M[1][1] - M[0][1]*rph.get(k2, 0))/d; b = (M[0][0]*rph.get(k2, 0) - M[1][0]*rph.get(k1, 0))/d
            sol = (a, b, d, M); break
    chk = padd(padd(rph, rT22, -sol[0]), rT4, -sol[1])
    print('physical read -8 detZ^2 = a T22 + b T4 mod span: (a,b) =', sol[:2], ' residual zero:', not chk, ' sample 2x2 quotient minor', sol[2])
    print('physical read in primitive span alone?', not rph)
