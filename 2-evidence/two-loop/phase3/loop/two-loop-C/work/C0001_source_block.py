"""C1.1 pilot sub-block (track C): the 12 transverse CK conversions absorbed by three theta^5 sources.

Selected sector (A17 notation): m = 18, k = 6, u = 3. NOTE-A-0017-5/7: the 12 converted tangent
D's annihilate every Y, so in the u = 3 sector they must fill the 4 non-Y tangent slots of the
(at least) three one-Y order-theta^5 three-form terms
    Y^a (lambda gamma_ab theta)(lambda R_cd(H) theta)(theta gamma^{bcd} theta)      [2305.19898 (4.32)]
and each source's Y-slot takes one non-tangent spin derivative w_i.  We take, as in A's second
transverse control (NOTE-A-0017-7), two copies (one per loop shift) of the six transverse rows
a_hj = gamma_h gamma_j lambda (h = 3,4; j = 0,1,2; unit invariant factors) on A's normal line
lambda(t) = e_0 + t e_7, and A's three physical flux fixtures.  We compute exactly the full
Berezin contraction
    P(t; w1,w2,w3) = < D_w1 D_w2 D_w3 D_a1..D_a6 D_a1'..D_a6' | Phi_1 Phi_2 Phi_3 >
(a trilinear form in the w's on the 9-dim quotient spinors/tangent), as a polynomial in t.
This is one factor of the selected sector's corner value, NOT a matched or physical coefficient:
it omits the vertical intrinsic rows, the loop measures, the theta core, the apex/short-time caps.
A zero would prune the selected sector; a nonzero value fixes its normal order.
Exact integer arithmetic (numpy int64 with overflow guards / Python ints) and exact interpolation.
"""
import os as _os, sys as _sys
_A = _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..', 'two-loop-A', 'work')
if _os.path.isdir(_A):
    _sys.path.insert(0, _os.path.abspath(_A))   # A's fixture modules, read-only

import json
from fractions import Fraction
from itertools import combinations, permutations, product
import numpy as np
from A0017_source_filtration import curvature, physical_flux, TRIPLE, C, PAIRS, PERMS
from A0017_physical_cut import blade, S, A
from A0017_loop_measure import seq
from A0016_geometry import unit, sum_scaled, rref

FIXTURES = ((0, (1, 3, 4)), (2, (1, 4, 8)), (3, (2, 4, 6)))   # A17 source-filtration fluxes
DIRS = [(h, j) for h in (3, 4) for j in range(3)]               # six transverse rows


def perm_sign(p):
    return (-1) ** sum(a > b for i, a in enumerate(p) for b in p[i+1:])


def source_tables(t, flux):
    """F(w; v_p1..v_p4) for all 32 unit spinors w and all ordered 4-subsets (increasing) of DIRS."""
    lam = np.array(sum_scaled(unit(0), unit(7), t), dtype=object)
    lc = lam.dot(C.astype(object))
    vs = np.array([seq(d, list(lam)) for d in DIRS], dtype=object)          # 6 x 32
    # tangency check: Y(v) = 0
    for a in A:
        assert not any(lc.dot(blade((a,)).astype(object)).dot(v) for v in vs)
    # Y^a(w) for unit w: row a of lc @ gamma_a  -> 11 x 32
    Y = np.array([lc.dot(blade((a,)).astype(object)) for a in A], dtype=object)
    Z = np.array([[S[a]*S[b]*lc.dot(blade((a, b)).astype(object)).dot(vs.T) if a != b else np.zeros(6, dtype=object)
                   for b in A] for a in A], dtype=object)                    # 11 x 11 x 6
    Fv = np.einsum('aw,abi->wbi', Y, Z)                                      # 32 x 11 x 6
    R = np.array([lc.dot(block.astype(object)).dot(vs.T) for block in curvature(flux)], dtype=object)  # 55 x 6
    keys = [(b, h) for h, (c, d) in enumerate(PAIRS) for b in A if (b, c, d) in TRIPLE]
    M = np.zeros((11, 6, 6, 6), dtype=object)       # M[b][j,k,l] = sum_h R[h][j] G_(b,h)[k,l]
    for (b, h) in keys:
        Gk = vs.dot(TRIPLE[b, PAIRS[h][0], PAIRS[h][1]].astype(object)).dot(vs.T)
        M[b] += np.einsum('j,kl->jkl', R[h], Gk)
    table = {}
    for sub in combinations(range(6), 4):
        tot = np.zeros(32, dtype=object)
        for (i, j, k, l), s in PERMS:
            pi, pj, pk, pl = sub[i], sub[j], sub[k], sub[l]
            for b in A:
                c = M[b, pj, pk, pl]
                if c:
                    tot = tot + s * c * Fv[:, b, pi]
        table[sub] = tot
    return table


_COEFFS = None


def block_coefficients():
    """c(S1,S2,S3): signed count of Berezin distributions of the 12 tangent D's (two copies of six
    directions; D-order a1..a6, a1'..a6') into three ordered blocks with direction sets S_i
    (slots ordered by increasing direction id).  Independent of t."""
    global _COEFFS
    if _COEFFS is not None:
        return _COEFFS
    ids = [(d, 0) for d in range(6)] + [(d, 1) for d in range(6)]
    acc = {}
    n = 0
    for B1 in combinations(range(12), 4):
        rest = [x for x in range(12) if x not in B1]
        for B2 in combinations(rest, 4):
            B3 = tuple(x for x in rest if x not in B2)
            blocks = (B1, B2, B3)
            dirs = [tuple(ids[x][0] for x in B) for B in blocks]
            if any(len(set(d)) < 4 for d in dirs):
                continue
            sgn = perm_sign(list(B1) + list(B2) + list(B3))
            for d in dirs:
                srt = sorted(d)
                sgn *= perm_sign([srt.index(x) for x in d])
            key = tuple(tuple(sorted(d)) for d in dirs)
            acc[key] = acc.get(key, 0) + sgn
            n += 1
    _COEFFS = ({k: v for k, v in acc.items() if v}, n, len(acc))
    return _COEFFS


def contraction(tables):
    """P = Alt_{w1,w2,w3} T,  T = sum_{S} c(S) F1(.;S1) x F2(.;S2) x F3(.;S3).  (w-crossing signs
    are even because each block carries four tangent D's.)"""
    coeffs, n, ntrip = block_coefficients()
    T = np.zeros((32, 32, 32), dtype=object)
    for (S1, S2, S3), c in coeffs.items():
        T += c * np.einsum('a,b,c->abc', tables[0][S1], tables[1][S2], tables[2][S3])
    P = np.zeros_like(T)
    for perm in permutations(range(3)):
        P += perm_sign(perm) * np.transpose(T, perm)
    return P, n


def quotient_basis():
    """9 spinors spanning the quotient of spinor space by the tangent space at a generic t (we use unit
    spinors complementary to A's tangent basis at t = 0 plus the conormal index 7 direction)."""
    return None


def run(tvals):
    fluxes = [physical_flux(i, pol) for i, pol in FIXTURES]
    samples = {}
    for t in tvals:
        tables = [source_tables(t, f) for f in fluxes]
        P, count = contraction(tables)
        samples[t] = P
    return samples, count


def interpolate(samples):
    ts = sorted(samples)
    n = len(ts)
    V = [[Fraction(t) ** k for k in range(n)] for t in ts]
    # solve Vandermonde for each tensor entry at once via exact Gaussian elimination
    from A0016_geometry import rref as _rref
    flat = {t: samples[t].reshape(-1) for t in ts}
    nz = [i for i in range(32**3) if any(flat[t][i] for t in ts)]
    rows = [V[r] + [Fraction(int(flat[ts[r]][i])) for i in nz] for r in range(n)]
    # Gauss-Jordan on the augmented Vandermonde
    M = [row[:] for row in rows]
    for c in range(n):
        p = next(r for r in range(c, n) if M[r][c] != 0)
        M[c], M[p] = M[p], M[c]
        piv = M[c][c]
        M[c] = [x / piv for x in M[c]]
        for r in range(n):
            if r != c and M[r][c] != 0:
                f = M[r][c]
                M[r] = [x - f * y for x, y in zip(M[r], M[c])]
    coeffs = {nz[j]: [M[k][n + j] for k in range(n)] for j in range(len(nz))}
    return coeffs


def main():
    deg_bound = 3 * 7          # each source polynomial has t-degree <= 7 (lambda x3, four linear tangents)
    tvals = list(range(-11, 12))   # 23 points > deg_bound + 1
    samples, count = run(tvals)
    coeffs = interpolate(samples)
    # consistency: check one extra point
    extra, _ = run([13])
    for idx, co in list(coeffs.items())[:200]:
        assert sum(c * 13**k for k, c in enumerate(co)) == extra[13].reshape(-1)[idx]
    orders = [next((k for k, c in enumerate(co) if c != 0), None) for co in coeffs.values()]
    orders = [o for o in orders if o is not None]
    lowest = min(orders) if orders else None
    # rank of the lowest-order coefficient tensor as a trilinear form (flattenings)
    lead = np.zeros(32**3, dtype=object)
    for idx, co in coeffs.items():
        lead[idx] = co[lowest] if lowest is not None else 0
    lead = lead.reshape(32, 32, 32)
    def flat_rank(T, axis):
        M = np.moveaxis(T, axis, 0).reshape(32, -1)
        rows = [list(map(Fraction, r)) for r in M if any(r)]
        return len(rref(rows, M.shape[1])[1]) if rows else 0
    highest = max(len(co) - 1 - next((k for k, c in enumerate(reversed(co)) if c != 0), len(co)) for co in coeffs.values()) if coeffs else None
    out = dict(sector='m=18, k=6, u=3; 12 transverse conversions (2 x six a_hj) on three theta^5 single-Y sources',
               fixtures=[dict(null_modes=[i, i+5], three_form=pol) for i, pol in FIXTURES],
               nonvanishing_tangent_distributions=count, direction_triples_with_nonzero_coefficient=len(block_coefficients()[0]),
               entries_nonzero=len(coeffs),
               lowest_normal_order=lowest,
               highest_normal_order=highest,
               leading_tensor_flattening_ranks=[flat_rank(lead, a) for a in range(3)] if lowest is not None else None,
               sample_leading_entries={str(np.unravel_index(i, (32, 32, 32))): str(co[lowest])
                                       for i, co in list(coeffs.items())[:6]} if lowest is not None else {},
               interpolation_points=tvals, check_point=13)
    print(json.dumps(out, indent=1, default=str))
    return out


# ---------------------------------------------------------------------------------------------
# General version: twelve distinct tangent vectors (two copies of the six transverse rows, the
# second copy shifted by a tangent partner u_j, i.e. an independent smoothing shift).

def tangent_vectors(t, shift):
    lam = list(sum_scaled(unit(0), unit(7), t))
    a = [seq(d, lam) for d in DIRS]
    if shift is None:
        b = [x[:] for x in a]
    elif shift == 'vertical':          # partner: vertical row gamma_h gamma_{j+5} lambda (t-suppressed)
        u = [seq((h, j + 5), lam) for (h, j) in DIRS]
        b = [[x + y for x, y in zip(p, q)] for p, q in zip(a, u)]
    elif shift == 'generic':           # partner: fixed pseudo-random integral tangent combinations
        from A0017_source_filtration import tangent_basis
        _, basis = tangent_basis(t)
        rng = np.random.default_rng(20261120)
        coeff = rng.integers(-1, 2, (6, 23))
        u = [list(np.array(c, dtype=object).dot(basis.astype(object))) for c in coeff]
        b = [[x + y for x, y in zip(p, q)] for p, q in zip(a, u)]
    elif shift == 'transverse_b':      # partner: c_h Gamma_11 / c_4 c_5 rows, cycled
        ub = [seq((3, 10), lam), seq((4, 10), lam), seq((3, 4), lam)]
        b = [[x + y for x, y in zip(p, ub[i % 3])] for i, p in enumerate(a)]
    else:
        raise ValueError(shift)
    return np.array(lam, dtype=object), np.array(a + b, dtype=object)


def general_tables(t, flux, shift, wbasis):
    lam, vs = tangent_vectors(t, shift)
    lc = lam.dot(C.astype(object))
    for a in A:
        assert not any(lc.dot(blade((a,)).astype(object)).dot(v) for v in vs)
    W = np.array([unit(i) for i in wbasis], dtype=object).T                  # 32 x 9
    Y = np.array([lc.dot(blade((a,)).astype(object)).dot(W) for a in A], dtype=object)    # 11 x 9
    Z = np.zeros((11, 11, 12), dtype=object)
    for a in A:
        for b in A:
            if a != b:
                Z[a, b] = S[a]*S[b]*lc.dot(blade((a, b)).astype(object)).dot(vs.T)
    Fv = np.einsum('aw,abi->wbi', Y, Z)                                       # 9 x 11 x 12
    R = np.array([lc.dot(block.astype(object)).dot(vs.T) for block in curvature(flux)], dtype=object)
    keys = [(b, h) for h, (c, d) in enumerate(PAIRS) for b in A if (b, c, d) in TRIPLE]
    M = np.zeros((11, 12, 12, 12), dtype=object)
    for (b, h) in keys:
        Gk = vs.dot(TRIPLE[b, PAIRS[h][0], PAIRS[h][1]].astype(object)).dot(vs.T)
        M[b] += np.einsum('j,kl->jkl', R[h], Gk)
    table = {}
    for sub in combinations(range(12), 4):
        tot = np.zeros(len(wbasis), dtype=object)
        for (i, j, k, l), s in PERMS:
            pi, pj, pk, pl = sub[i], sub[j], sub[k], sub[l]
            col = M[:, pj, pk, pl]
            for b in A:
                if col[b]:
                    tot = tot + s * col[b] * Fv[:, b, pi]
        table[sub] = tot
    return table


_PARTS = None


def partitions12():
    global _PARTS
    if _PARTS is None:
        out = []
        for B1 in combinations(range(12), 4):
            rest = [x for x in range(12) if x not in B1]
            for B2 in combinations(rest, 4):
                B3 = tuple(x for x in rest if x not in B2)
                out.append((B1, B2, B3, perm_sign(list(B1) + list(B2) + list(B3))))
        _PARTS = out
    return _PARTS


def general_P(t, shift, wbasis):
    fluxes = [physical_flux(i, pol) for i, pol in FIXTURES]
    tabs = [general_tables(t, f, shift, wbasis) for f in fluxes]
    n = len(wbasis)
    T = np.zeros((n, n, n), dtype=object)
    for B1, B2, B3, s in partitions12():
        x, y, z = tabs[0][B1], tabs[1][B2], tabs[2][B3]
        if any(x) and any(y) and any(z):
            T += s * np.einsum('a,b,c->abc', x, y, z)
    P = np.zeros_like(T)
    for perm in permutations(range(3)):
        P += perm_sign(perm) * np.transpose(T, perm)
    return P


def pick_wbasis(t=2):
    lam = np.array(sum_scaled(unit(0), unit(7), t), dtype=object)
    lc = lam.dot(C.astype(object))
    chosen, rows = [], []
    for i in range(32):
        y = [int(lc.dot(blade((a,)).astype(object)).dot(np.array(unit(i), dtype=object))) for a in A]
        if len(rref(rows + [y], 11)[1]) > len(rows):
            rows.append(y); chosen.append(i)
    assert len(chosen) == 9
    return chosen


def poly_in_t(shift, wbasis, tvals):
    samples = {t: general_P(t, shift, wbasis) for t in tvals}
    n = len(wbasis)
    idx = [(i, j, k) for i in range(n) for j in range(i+1, n) for k in range(j+1, n)]
    m = len(tvals)
    V = [[Fraction(t) ** p for p in range(m)] for t in tvals]
    Mx = [V[r] + [Fraction(int(samples[tvals[r]][e])) for e in idx] for r in range(m)]
    for c in range(m):
        p = next(r for r in range(c, m) if Mx[r][c] != 0)
        Mx[c], Mx[p] = Mx[p], Mx[c]
        pv = Mx[c][c]
        Mx[c] = [x / pv for x in Mx[c]]
        for r in range(m):
            if r != c and Mx[r][c] != 0:
                f = Mx[r][c]
                Mx[r] = [x - f * y for x, y in zip(Mx[r], Mx[c])]
    return {e: [Mx[k][m + q] for k in range(m)] for q, e in enumerate(idx)}, samples


def general_main(shifts=(None, 'vertical', 'transverse_b', 'generic')):
    wb = pick_wbasis()
    tvals = list(range(-11, 12))
    res = {}
    for sh in shifts:
        coeffs, samples = poly_in_t(sh, wb, tvals)
        # verify at an extra point
        Pex = general_P(13, sh, wb)
        for e, co in coeffs.items():
            assert sum(c * 13**k for k, c in enumerate(co)) == Pex[e]
        nz = {e: co for e, co in coeffs.items() if any(co)}
        orders = [next(k for k, c in enumerate(co) if c) for co in nz.values()]
        low = min(orders) if orders else None
        lead = {str(e): str(co[low]) for e, co in nz.items() if co[low]} if low is not None else {}
        res[str(sh)] = dict(nonzero_alternating_components=len(nz), of=len(coeffs),
                            lowest_normal_order=low,
                            leading_components=dict(list(lead.items())[:8]),
                            leading_component_count=len(lead))
    return dict(w_quotient_basis_unit_spinors=wb, interpolation_points=tvals, check_point=13,
                results=res)


def omega_invariance(tvals=(2, -3)):
    """Exact check that P depends on the 12 conversion vectors only through their wedge:
    a unimodular (det 1) integral mixing leaves P unchanged; scaling one vector by 3 scales P by 3."""
    global tangent_vectors
    orig = tangent_vectors
    Mx = np.triu(np.random.default_rng(7).integers(-2, 3, (12, 12)), 1) + np.eye(12, dtype=np.int64)
    wb = pick_wbasis()
    out = []
    try:
        for t in tvals:
            P1 = general_P(t, 'generic', wb)
            tangent_vectors = lambda tt, sh: (orig(tt, 'generic')[0], np.array(Mx, dtype=object).dot(orig(tt, 'generic')[1]))
            P2 = general_P(t, 'generic', wb)
            tangent_vectors = lambda tt, sh: (orig(tt, 'generic')[0], np.vstack([3 * orig(tt, 'generic')[1][:1], orig(tt, 'generic')[1][1:]]))
            P3 = general_P(t, 'generic', wb)
            tangent_vectors = orig
            out.append(dict(t=t, unimodular_mixing_invariant=bool((P1 == P2).all()),
                            linear_in_each_vector=bool((P3 == 3 * P1).all())))
    finally:
        tangent_vectors = orig
    assert all(r['unimodular_mixing_invariant'] and r['linear_in_each_vector'] for r in out)
    return out


if __name__ == '__main__':
    out = dict(common_shift_coefficients=dict(nonzero=len(block_coefficients()[0]), distributions=block_coefficients()[1], direction_triples=block_coefficients()[2]))
    out.update(general_main())
    out['omega_dependence_check'] = omega_invariance()
    print(json.dumps(out, indent=1, default=str))
