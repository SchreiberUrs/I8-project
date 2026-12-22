"""Scan of the Fischer/Casimir eigenvalue formulas of NOTE-B-0004-4 (seven fields, d=4)
and NOTE-B-0005-10 (eight fields, d=5) over all partitions with <= d rows.
Checks that the only zero is nu=(2,2,1,1) at the lowest grade.  (Tests the stated
formula's consequences, not the derivation of the formula.)"""
from fractions import Fraction as Q
def parts(n, maxrows, maxpart=None):
    if maxpart is None: maxpart = n
    if n == 0: yield (); return
    if maxrows == 0: return
    for k in range(min(n, maxpart), 0, -1):
        for r in parts(n - k, maxrows - 1, k): yield (k,) + r
def c(nu, d): return sum(x * (x + d + 1 - 2 * i) for i, x in enumerate(nu, 1))
res7 = []
for k in range(0, 6):
    r, p, N = k + 2, 2 * k + 1, 3 * k + 6
    z = [nu for nu in parts(N, 4) if 3 * p + Q(c(nu, 4) - 3 * r * (r + 1) - (6 - 2 * r) * p, 2) == 0]
    res7.append((k, z))
res8 = []
for r in range(2, 9):
    N, p = 3 * r, 2 * r - 3
    z = [nu for nu in parts(N, 5) if 3 * p + Q(c(nu, 5) - 3 * r * (r + 5 - 3) - (6 - 2 * r) * p, 2) == 0]
    res8.append((2 * r - 2, z))
print("seven fields (k, zero-eigenvalue partitions):", res7)
print("eight fields (T, zero-eigenvalue partitions):", res8)
