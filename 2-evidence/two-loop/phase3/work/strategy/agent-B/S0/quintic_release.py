#!/usr/bin/env python3
"""The unit quintic (and cubic) of the release, as coded in the public release.

Strategy agent B, I8 project, stage S0.

The functions `states`, `adapted`, `open_at` and `sg` are transcribed from
    certificates/20261116T141606Z-seven-current.zip :: work/second-night/mixed_checks.py
    (with `sg` and `U` from night_two_plane_density.py),
`opened` from
    D9-ordinary-ten-wave.zip :: research-checkout/d9_mixed.py,
`four_vector` from
    certificates/20261116T141606Z-seven-current.zip :: step8_checks.py,
all inside the public I8/2-evidence/order-three-code/certificates.zip.  They are
the release's formulas for its first-order tensor; nothing here is mine except the
determinant routine and the removal of caches and file access.  The transcription
is validated in s0_quintic.py by the equalities that the release itself asserts
(`opened` against `open_at`).

Conventions of the release: a leg is (momentum h in Z^5, polarization p in Z^5).
For a vector leg p is the vector, with p.h = 0.  For a form leg p is a potential,
the form being h ^ p.  `open_at(ids, h, p, vec, first)` contracts the legs `ids`
(two for the cubic, four for the quintic) and returns five numbers for the
remaining leg at momentum -sum: a vector if the number of vector legs among `ids`
is even, a form potential otherwise.
"""
from fractions import Fraction as F
from itertools import combinations

def dot(x, y): return sum(a * b for a, b in zip(x, y))
def add(*vs): return tuple(map(sum, zip(*vs)))
def scale(x, k): return tuple(k * a for a in x)
def unit(n, i): return tuple(int(i == j) for j in range(n))
U = tuple(unit(5, i) for i in range(5))

def det(rows):
    """exact determinant (fraction-free elimination); my own routine"""
    m = [list(r) for r in rows]; n = len(m)
    if n == 0: return 1
    sign, last = 1, 1
    for k in range(n - 1):
        piv = next((i for i in range(k, n) if m[i][k]), None)
        if piv is None: return 0
        if piv != k: m[k], m[piv] = m[piv], m[k]; sign = -sign
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                m[i][j] = (m[k][k] * m[i][j] - m[i][k] * m[k][j]) / last if isinstance(last, F) or any(isinstance(t, F) for t in (m[k][k], m[i][j], m[i][k], m[k][j])) else (m[k][k] * m[i][j] - m[i][k] * m[k][j]) // last
        last = m[k][k]
    return sign * m[-1][-1]

sg = lambda m, n: (-1) ** sum(bool(m & (1 << a)) and bool(n & (1 << b)) for a, b in combinations(range(4), 2))

def adapted(h):
    for boost in combinations(U, 4 - len(h)):
        four = tuple(h) + boost
        for v in U:
            d = det((*four, v))
            if d:
                return four + (v, d)
    return None

def states(f, h):
    n = tuple(det(f[:4] + (e,)) for e in U)
    u = f[4]
    out = [n]
    for mask in range(1, 16):
        k = mask.bit_length() - 1; t = f[k]; a = out[mask ^ (1 << k)]
        if not any(a) or mask == 15:
            v = (0,) * 5
        elif bin(mask).count("1") % 2:
            v = add(scale(t, dot(u, a)), scale(u, -dot(t, a)))
        else:
            v = tuple(det((h, u, t, a, e)) for e in U)
        out.append(v)
    return out

def open_at(ids, h, p, vec, first=False):
    side = tuple(tuple(h[i]) for i in ids)
    f = adapted(side)
    if f is None: return (F(0),) * 5
    z = {0: 1}
    for j in ids:
        ss = states(f, tuple(h[j])); dd = {}
        for k, s in enumerate(ss):
            if bin(k).count("1") % 2 != (j in vec): continue
            value = dot(s, p[j])
            if not value: continue
            for m, t in z.items():
                if not m & k: dd[m | k] = dd.get(m | k, 0) + t * value * sg(m, k)
        z = dd
    inner = states(f, scale(add(*side), -1))
    return tuple(F(sum(t * (sg(15 ^ m, m) if first else sg(m, 15 ^ m)) * inner[15 ^ m][j] for m, t in z.items())) / F(f[5]) ** 4 for j in range(5))

def det5(a, b, c, d, e): return det((a, b, c, d, e))
def o4(h): return tuple(det5(*h, e) for e in U)

def opened(hh, pp, mask):
    """d9_mixed.opened: the quintic on four legs, at most one of them a vector (bit of `mask`)"""
    from math import prod
    normal = o4(hh)
    if not any(normal): return (0,) * 5
    h = tuple(hh) + (scale(add(*hh), -1),)
    n = [dot(normal, a) for a in pp]
    if mask:
        vi = mask.bit_length() - 1
        ev = tuple(i for i in range(4) if i != vi)
        x = pp[vi]
        return tuple(sum((dot(h[t], e) * dot(pp[t], x) - dot(h[t], x) * dot(pp[t], e)) * prod(n[i] for i in ev if i != t) for t in ev) for e in U)
    return tuple(sum(det5(h[i], pp[i], h[j], pp[j], e) * prod(n[t] for t in range(4) if t not in (i, j)) for i, j in combinations(range(4), 2)) for e in U)

def four_vector(fields):
    """step8_checks.four_vector: four vector legs -> (momentum, output)"""
    momenta, pols = zip(*fields)
    assert all(dot(h, x) == 0 for h, x in fields)
    coefficient = det([[dot(x, h) for h in momenta] for x in pols])
    output = tuple(coefficient * det((*momenta, unit(5, j))) for j in range(5))
    return add(*momenta), output
