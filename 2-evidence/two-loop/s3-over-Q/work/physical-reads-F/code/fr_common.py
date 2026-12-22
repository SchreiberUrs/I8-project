"""physical-reads-F: shared helpers (own code). Witt frame: axes 0-4 = e1..e5, 5-9 = f1..f5, 10 = t.
Metric eta(e_i,f_i)=1, eta(t,t)=1. All tensors carry axis indices; inputs from insertion_map are raised."""
import sys
from fractions import Fraction as F
from pathlib import Path
import numpy as np
PI0 = Path(__file__).resolve().parents[2] / 'twisted' / 'pi0'
sys.path.insert(0, str(PI0))
import insertion_map as im          # imported primitives (lifts, symbol D(p)) -- allowed by brief
N = 11
def dual(a): return a + 5 if a < 5 else (a - 5 if a < 10 else 10)
ETA = np.zeros((N, N), dtype=object)
for a in range(N):
    for b in range(N): ETA[a, b] = F(1) if b == dual(a) else F(0)
def zeros(*shape):
    z = np.empty(shape, dtype=object); z.fill(F(0)); return z
def vec(d):
    v = zeros(N)
    for a, x in d.items(): v[a] = F(x)
    return v
def lower(v): return ETA.dot(v)
def sym_from_im(H):
    """insertion_map metric dict {(a,b) a<=b: v} (independent entries, raised) -> full raised matrix."""
    M = zeros(N, N)
    for (a, b), v in H.items():
        M[a, b] += F(v)
        if a != b: M[b, a] += F(v)
    return M
def form_from_mask(C, deg):
    """raised p-form dict {mask: v} (component C^{a1<..<ap}) -> fully antisymmetric array."""
    from itertools import permutations
    A = zeros(*([N] * deg))
    for m, v in C.items():
        ids = [i for i in range(N) if m >> i & 1]
        assert len(ids) == deg
        for perm in permutations(range(deg)):
            sgn = perm_sign(perm)
            A[tuple(ids[p] for p in perm)] += sgn * F(v)
    return A
def perm_sign(seq):
    seq = list(seq); s = 1
    for i in range(len(seq)):
        for j in range(i + 1, len(seq)):
            if seq[i] > seq[j]: s = -s
            elif seq[i] == seq[j]: return 0
    return s
# Levi-Civita in the coordinate orientation e1..e5 f1..f5 t (axes 0..10), eps_{0..10} = +1 (lower indices)
def eps_sign(idx): return perm_sign(idx)
