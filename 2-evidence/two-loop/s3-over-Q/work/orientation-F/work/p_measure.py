#!/usr/bin/env python3
"""FOLLOWUP-003: the Lebesgue measure against the holomorphic top form, in a Witt frame with e_i.f_j = delta_ij, e_0^2 = 1 (Gate A2, section 5).
orientation-F (Fable), 26 Nov 2026.   Exact (Gaussian integers).
Top form of the twisted model:  vol_hol = dt ^ prod_a (dzbar^a ^ dz^a),  dz^a, dzbar^a the coframe dual to (e_a, f_a), dt dual to e_0.
Two real forms of the same complexified frame:
  E: Euclidean R^11, e_a = (d_x - i d_y)/sqrt2, f_a = conj(e_a) for a = 1..5, e_0 = d_tau.
  M: Minkowski R^(1,10) (mostly plus), e_1 = (d_t + d_x)/sqrt2, f_1 = (d_x - d_t)/sqrt2 real null, e_a, f_a complex for a = 2..5, e_0 real spacelike.
Output: vol_hol / d^11x (a fourth root of unity), the frame metric, and the phase of  I = -S_E  resp.  I = i S_M  relative to  integral of vol_hol * L."""
import itertools
from fractions import Fraction as Fr
def det(M):
    n = len(M); tot = 0
    for p in itertools.permutations(range(n)):
        s = (-1) ** sum(p[i] > p[j] for i in range(n) for j in range(i + 1, n)); t = s
        for i in range(n): t = t * M[i][p[i]]
        tot += t
    return tot
def plane(kind):
    """2 x 2 block: rows = coframe (dzbar, dz) in the real coordinates; returns (block, e, f, eta)"""
    if kind == "C":    # complex plane, coordinates (x, y), eta = diag(1, 1); factor 1/sqrt2 squared is kept as 1/2 on the determinant
        return [[1, -1j], [1, 1j]], (1, -1j), (1, 1j), (1, 1)
    if kind == "LC":   # light-cone plane, coordinates (t, x), eta = diag(-1, 1): e = (d_t + d_x)/sqrt2, f = (d_x - d_t)/sqrt2; dz = (dt + dx)/sqrt2, dzbar = (dx - dt)/sqrt2
        return [[-1, 1], [1, 1]], (1, 1), (-1, 1), (-1, 1)
for name, kinds, weight in (("E (Euclidean, weight exp(-S_E/hbar))", ["C"] * 5, -1), ("M (Minkowski, weight exp(i S_M/hbar))", ["LC"] + ["C"] * 4, 1j)):
    ratio = 1; ok = True
    for k in kinds:
        blk, e, f, eta = plane(k); d2 = det(blk) / 2                                    # (dzbar ^ dz)(d_1, d_2) with the 1/sqrt2 factors
        ef = (e[0] * f[0] * eta[0] + e[1] * f[1] * eta[1]) / 2; ee = (e[0] * e[0] * eta[0] + e[1] * e[1] * eta[1]) / 2; ff = (f[0] * f[0] * eta[0] + f[1] * f[1] * eta[1]) / 2
        ok = ok and ef == 1 and ee == 0 and ff == 0; ratio *= d2
    phase = weight / ratio            # I = weight * integral d^11x L = (weight / ratio) * integral vol_hol L
    print("%s: frame is Witt (e.f = 1, e.e = f.f = 0): %s;  vol_hol / d^11x = %s;  I = (%s) * integral of vol_hol * L;  its square: %s" % (name, ok, ratio, phase, phase * phase))
