"""Own exact sparse linear algebra on insertion_map's free symbol D(p) (used to verify boundary reductions)."""
from fractions import Fraction as F
from fr_common import im
def full_basis():
    fb = im.basis()
    return list(fb) + [('K' + t, k) for (t, k) in fb]
def dcols(p):
    B = full_basis(); idx = {k: i for i, k in enumerate(B)}
    cols = []
    for key in B:
        out = im.differential(p, {key: F(1)})
        cols.append({idx[k]: F(v) for k, v in out.items() if v})
    return B, idx, cols
def solve(cols, target, nrows):
    """find z with sum_j z_j cols[j] = target (dict row->value); exact Gauss-Jordan on columns. returns z or None."""
    # eliminate: maintain pivot rows
    piv = {}   # row -> (col vector dict, combination dict)
    for j, c in enumerate(cols):
        v = dict(c); comb = {j: F(1)}
        for r in sorted(list(v.keys())):
            pass
        v, comb = reduce(v, comb, piv)
        if v:
            r = min(v); piv[r] = (v, comb)
    t = dict(target); comb = {}
    t, comb = reduce(t, comb, piv)
    if t: return None, len(piv)
    return {j: -x for j, x in comb.items()}, len(piv)
def reduce(v, comb, piv):
    v = dict(v); comb = dict(comb)
    changed = True
    while True:
        rows = [r for r in v if r in piv]
        if not rows: return v, comb
        r = min(rows); pv, pc = piv[r]; fac = v[r] / pv[r]
        for k, x in pv.items():
            y = v.get(k, 0) - fac * x
            if y: v[k] = y
            else: v.pop(k, None)
        for k, x in pc.items():
            y = comb.get(k, 0) - fac * x
            if y: comb[k] = y
            else: comb.pop(k, None)
