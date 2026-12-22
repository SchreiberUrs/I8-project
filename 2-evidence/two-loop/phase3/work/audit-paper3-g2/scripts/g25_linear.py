"""G2.5 exact linear algebra on the assembled reads (output of g25_assemble.py).
Checks ranks, fills, minors, and counts how many of the membership equations are
genuine tests (i.e. not forced by identities among the read functionals or by a
column that vanishes on all earlier rows).  Pure Python fractions.
Usage: python3 -I -B g25_linear.py ../out/g25_assemble.json
"""
import json, sys
from fractions import Fraction as Q
from pathlib import Path
src = json.loads(Path(sys.argv[1]).read_bytes())
names = list(src['nine_rows']); R9 = [list(map(Q, src['nine_rows'][n])) for n in names]
F = list(map(Q, src['F']['row']))
P = 65537
def rref(M):
    A = [list(r) for r in M]; piv = []; rk = 0
    for c in range(len(A[0])):
        p = next((r for r in range(rk, len(A)) if A[r][c] != 0), None)
        if p is None: continue
        A[rk], A[p] = A[p], A[rk]; z = A[rk][c]; A[rk] = [x / z for x in A[rk]]
        for r in range(len(A)):
            if r != rk and A[r][c] != 0:
                f = A[r][c]; A[r] = [a - f * b for a, b in zip(A[r], A[rk])]
        piv.append(c); rk += 1
    return A[:rk], piv
def rank(M): return len(rref(M)[1])
def nullspace(M):
    """basis of {x : M x = 0}"""
    Rr, piv = rref(M); n = len(M[0]); free = [c for c in range(n) if c not in piv]; out = []
    for f in free:
        x = [Q(0)] * n; x[f] = Q(1)
        for r, c in zip(Rr, piv): x[c] = -r[f]
        out.append(x)
    return out
def det(M):
    A = [list(r) for r in M]; n = len(A); d = Q(1)
    for c in range(n):
        p = next((r for r in range(c, n) if A[r][c] != 0), None)
        if p is None: return Q(0)
        if p != c: A[c], A[p] = A[p], A[c]; d = -d
        d *= A[c][c]
        for r in range(c + 1, n):
            f = A[r][c] / A[c][c]; A[r] = [a - f * b for a, b in zip(A[r], A[c])]
    return d
D9 = [r[:8] for r in R9]; GX9 = [r[8] for r in R9]
res = {}
res['paper_GX_column_matches'] = GX9 == [Q(-36), Q(-2640), Q(-105, 4), Q(10665, 4), Q(8640), Q(244755, 8), Q(104895, 2), Q(88), Q(-320)]
res['rank_D9'], res['rank_D9_GX'] = rank(D9), rank(R9)
vstar = [Q(x, 504) for x in (0, 12, 2, 8, 0, -5, 0, -8)]
res['vstar_fills_nine'] = all(sum(a * b for a, b in zip(r[:8], vstar)) == r[8] for r in R9)
res['Dh0_zero_on_nine'] = all(r[0] == 0 for r in R9)
# identities among the nine functionals: 3111 B1 = (12/7) 3111 B0 on every column incl. GX
i0, i1 = names.index('3111 B0'), names.index('3111 B1')
res['3111_B1_over_B0'] = sorted({str(b / a) for a, b in zip(R9[i0], R9[i1]) if a != 0})
res['3111_zero_pattern_equal'] = all((a == 0) == (b == 0) for a, b in zip(R9[i0], R9[i1]))
# left kernel of D9 = linear relations among the reads on the sextic image
LK = nullspace([list(col) for col in zip(*D9)])
res['dim_left_kernel_D9'] = len(LK)
res['left_kernel_on_GX'] = [str(sum(y * g for y, g in zip(v, GX9))) for v in LK]
# genuine conditions: drop the 3111 B1 row (proportional to B0 as functionals) -> 8 reads
R8 = [r for k, r in enumerate(R9) if k != i1]; D8 = [r[:8] for r in R8]
LK8 = nullspace([list(col) for col in zip(*D8)])
res['independent_reads'] = len(R8); res['genuine_membership_conditions_on_minimal_reads'] = len(LK8)
res['left_kernel_8_basis'] = [[str(x) for x in v] for v in LK8]
res['3210_a_plus_b_plus_c_on_all_columns'] = [str(R9[1][c] + R9[2][c] + R9[3][c]) for c in range(9)]
# kernel of D9 (freedom in v*)
K9 = nullspace(D9); res['dim_ker_D9'] = len(K9)
# tenth read
R10 = R9 + [F]; D10 = [r[:8] for r in R10]
res['rank_D10'], res['rank_D10_GX'] = rank(D10), rank(R10)
resF = F[8] - sum(a * b for a, b in zip(F[:8], vstar))
res['F_residual_of_vstar'] = str(resF); res['F_Dh0'] = str(F[0]); res['shift'] = str(resF / F[0])
vss = [vstar[0] + resF / F[0]] + vstar[1:]
res['vss'] = list(map(str, vss))
res['vss_equals_paper'] = vss == [Q(1, 189), Q(1, 42), Q(1, 252), Q(1, 63), Q(0), Q(-5, 504), Q(0), Q(-1, 63)]
res['vss_fills_ten'] = all(sum(a * b for a, b in zip(r[:8], vss)) == r[8] for r in R10)
rows = [R10[names.index(n)] if n != 'F' else F for n in ('3330', '3210 a', '3210 b', '3210 d', 'F')]
res['fifth_minor_rows_3330_3210abd_F_cols_h1h2h3h4h0'] = str(det([[r[c] for c in (1, 2, 3, 4, 0)] for r in rows]))
res['inv189_mod_65537'] = pow(189, -1, P)
# genuine content of the tenth read: does it impose any condition beyond the nine?  F(h0)!=0 and Dh0=0 on the nine rows
LK10 = nullspace([list(col) for col in zip(*[r for k, r in enumerate(D10) if k != i1])])
res['genuine_conditions_on_ten_reads'] = len(LK10)
res['tenth_read_imposes_new_condition'] = len(LK10) > len(LK8)
K10 = nullspace(D10); res['dim_ker_D10'] = len(K10)
res['ker_D10_basis'] = [[str(x) for x in v] for v in K10]
print(json.dumps(res, indent=1))
