"""
59_validate_evaluator.py -- the vectorized evaluator of onshelln.py against a slow reference that multiplies the
generators in the Grassmann algebra, on random samples of monomials at four and five points; and the exactness of the
modular matrix product used for the row sketches.
"""
import random
from wardn import *
rng = random.Random(3)
ok = True
for n, pat, ghost, D in ((4, (1,1,1,1), None, 16), (4, (1,1,1,2), 0, 17), (4, (0,1,1,1), 1, 17), (5, (1,1,1,1,1), None, 14),
                         (5, (0,1,1,1,2), None, 16), (5, (0,1,1,2,2), 0, 15), (5, (1,1,1,1,2), 0, 15), (5, (0,1,1,1,1), 1, 15), (5, (0,0,1,1,2), 1, 17)):
    monos = pattern_monomials(n, pat, ghost, D)
    sample = rng.sample(monos, min(len(monos), 300))
    ev = Evaluator(n, sample, pat)
    pt = Point(n, rng)
    V = ev(pt)
    R = reference_eval(pt, sample, ev.comp_masks)
    same = bool((V == R).all())
    # the reference has no components outside the pattern
    full = reference_eval(pt, sample[:40], list(range(1 << (2 * n))))
    outside = [m for m in range(1 << (2 * n)) if m not in set(ev.comp_masks)]
    clean = not full[outside].any()
    print(n, pat, ghost, D, len(monos), "evaluator == reference:", same, "; nothing outside the pattern:", clean, "; nonzero:", bool(V.any()))
    ok &= same and clean
# matmul_p
g = np.random.default_rng(1)
A = g.integers(0, P, size=(37, 700), dtype=np.int64); B = g.integers(0, P, size=(700, 29), dtype=np.int64)
ref = np.array([[sum(int(A[i, k]) * int(B[k, j]) for k in range(700)) % P for j in range(29)] for i in range(37)], dtype=np.int64)
print("matmul_p exact:", bool((matmul_p(A, B) == ref).all()))
ok &= bool((matmul_p(A, B) == ref).all())
print("ALL CHECKS PASSED" if ok else "SOME CHECK FAILED")
