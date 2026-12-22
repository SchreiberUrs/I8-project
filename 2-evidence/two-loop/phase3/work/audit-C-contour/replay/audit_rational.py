"""Exact sparse rational certificates for the supplied cubic and the contour signs."""
from collections import defaultdict
from fractions import Fraction
from itertools import combinations
from pathlib import Path
import json

import numpy as np
from A0017_physical_cut import G, S, charge_form
from A0016_geometry import PAIR_SIGNS

here = Path(__file__).resolve().parent
C = charge_form()
eye = np.eye(32, dtype=np.int64)
assert np.array_equal(C.T, -C) and np.array_equal(C.T @ C, eye)
assert all(np.array_equal(g.T, sig * g) for g, sig in zip(G, S))
assert (PAIR_SIGNS[0], PAIR_SIGNS[7]) == (1, 1)
assert np.array_equal(C.T @ eye[0], eye[31]) and np.array_equal(C.T @ eye[7], eye[24])
vectors = [C @ g for g in G]
pairs = list(combinations(range(11), 2))
bivectors = [C @ G[i] @ G[j] for i, j in pairs]
for u, v in [(0, 7), (31, 24)]:
    for q in vectors:
        assert q[u,u] == q[v,v] == q[u,v] + q[v,u] == 0
    for q in bivectors:
        assert q[u,u] == q[v,v] == 0
    assert any(q[u,v] + q[v,u] for q in bivectors)
eta_ts = 2 * sum(int(S[i] * S[j] * (q[0,7]+q[7,0]) * (q[31,24]+q[24,31]))
                 for (i,j), q in zip(pairs, bivectors))
assert eta_ts != 0

def add_scaled(row, addend, factor):
    for idx, coeff in addend.items():
        value = row.get(idx, 0) + factor * coeff
        if value:
            row[idx] = value
        else:
            row.pop(idx, None)

pivots = {}
def reduce_row(row, insert=False):
    row = row.copy()
    while row:
        i = min(row)
        if i in pivots:
            add_scaled(row, pivots[i], -row[i])
        else:
            if insert:
                factor = Fraction(1, row[i])
                pivots[i] = {j: c * factor for j, c in row.items()}
            break
    return row

for mat in vectors + bivectors:
    quad = {(i,j): int(mat[i,i] if i==j else mat[i,j]+mat[j,i])
            for i in range(32) for j in range(i,32)}
    for h in range(32):
        row = {tuple(sorted((h,i,j))): c for (i,j),c in quad.items() if c}
        reduce_row(row, insert=True)
    if mat is vectors[-1]:
        pure_rank = len(pivots)
rank = len(pivots)

fields = defaultdict(dict)
p = 1048573
data = json.loads((here / "C0006-phi-rational.json").read_bytes())
for theta, lam, c in data["phi"]:
    fields[tuple(theta)][tuple(sorted(lam))] = Fraction(c)
modular = {(tuple(theta),tuple(sorted(lam))): c for theta,lam,c in
           json.loads((here / "C0006-phi.json").read_bytes())["phi"]}
scale = modular[min(modular)]
fraction_mod = lambda c: c.numerator * pow(c.denominator,-1,p) % p
assert len(modular) == sum(map(len, fields.values()))
assert all(fraction_mod(c)*scale % p == modular[(t,m)] for t,row in fields.items() for m,c in row.items())
assert all(not reduce_row(row) for row in fields.values())
out = dict(ring="Q", prime_for_input_comparison=p, rational_terms=len(data["phi"]),
           pure_cubics_rank=pure_rank, cartan_cubics_rank=rank, quotient_dimension=5984-rank,
           component_count=len(fields), nonzero_remainders=0,
           charge_entries=[int(C[0,31]),int(C[7,24])],
           compact_gamma_Hermitian_after_Wick_rotation=True, both_pure_lines=True,
           four_endpoints_cartan=True, xi="1+ts", eta_over_ts=int(eta_ts))
assert (pure_rank, rank, len(fields)) == (352,1760,128)
path = here / "audit-rational.json"
path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
print(json.dumps(out))

