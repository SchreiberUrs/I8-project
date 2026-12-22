"""C5.2(a) (track C): the regulated loop zero-mode integrals of CK (1212.5175 eqs. 3.10-3.13) at the Cartan locus.

Regulator {Q,chi} = k[(lD)S + (l s_ab D)S^ab - N Nbar - N_ab Nbar^ab]  (eq. 3.11).
 - S-Berezin (23 odd s modulo s ~ s + Lambda_a g^a lbar): gives U(D) = prod_j (u(x_j).D), u(x) = (lbar x) lambda + sum_{a<b}
   (lbar g^ab x) w_ab(lambda), w_ab = LU(ab)^T lambda (the D-vector of (lambda g_ab D)), x_j a basis of C^32/span{G^a lbar}.
 - N-Gaussian (omega modulo omega ~ omega + Lambda_a (lambda g^a), omegabar modulo the lbar gauge): its pairing matrix is
   B_ij = <omega_i, u(x_j)>  (the same map u), so the normalised zero-mode 23-form is U/det B.
 - D^I Berezin of U/det B against the integrand's 9 D^I-vectors c_k: det[u(x_1..23) | c_1..c_9] / det B.
On A's line lambda(t) = e0 + t e7, lbar = e31 + e24 (eta = 32 t): exact t-orders (valuations over F_p[[t]]) of
U (gcd of 23x23 minors), det B (fixed generic omega-slice), the gauge spans, and det[U | c] for constant and for
lambda-built integrand vectors c.  Exact modular arithmetic.
"""
import os as _os, sys
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import json, itertools, time
import numpy as np
from C0004_bghost import *

KT = 14            # truncation order in t


def ps_inv(a):
    """inverse of a unit power series a (a[0] != 0) mod t^KT."""
    out = np.zeros(KT, dtype=np.int64)
    i0 = inv(a[0])
    out[0] = i0
    for k in range(1, KT):
        s = 0
        for j in range(1, k + 1):
            s += int(a[j]) * int(out[k - j])
        out[k] = (-s % P) * i0 % P
    return out


def ps_mul(a, b):
    out = np.zeros(KT, dtype=np.int64)
    for i in range(KT):
        if a[i]:
            out[i:] = (out[i:] + int(a[i]) * b[:KT - i]) % P
    return out


def val(a):
    nz = np.nonzero(a % P)[0]
    return int(nz[0]) if len(nz) else KT


def smith_valuations(A):
    """A: array (KT, m, n) of t-coefficients.  Invariant-factor valuations over F_p[[t]] (truncated)."""
    A = A.copy() % P
    m, n = A.shape[1], A.shape[2]
    rows, cols = list(range(m)), list(range(n))
    vals = []
    while rows and cols:
        best = None
        for i in rows:
            for j in cols:
                v = val(A[:, i, j])
                if best is None or v < best[0]:
                    best = (v, i, j)
                    if v == 0:
                        break
            if best is not None and best[0] == 0:
                break
        v, i, j = best
        if v >= KT:
            vals += [KT] * min(len(rows), len(cols))
            break
        vals.append(v)
        p = A[:, i, j]
        unit = np.concatenate([p[v:], np.zeros(v, dtype=np.int64)])
        uinv = ps_inv(unit)
        for r in rows:
            if r == i:
                continue
            a = A[:, r, j]
            if not np.any(a):
                continue
            # factor = a / p = (a / t^v) * uinv
            q = np.concatenate([a[v:], np.zeros(v, dtype=np.int64)])
            f = ps_mul(q, uinv)
            # row_r -= f * row_i  (polynomial multiplication per entry)
            for c in cols:
                if A[:, i, c].any():
                    A[:, r, c] = (A[:, r, c] - ps_mul(f, A[:, i, c])) % P
        rows.remove(i); cols.remove(j)
    return vals


def line_lambda():
    l0 = K.unit(0) % P
    l1 = K.unit(7) % P
    return l0, l1


def wvec(lam):
    return {(a, b): SF.LU((a, b)).T.dot(lam) % P for a, b in itertools.combinations(AX, 2)}


def u_map(lb, lam_parts, x, c0=1, c2=1):
    """u(x) as a polynomial in t: list of vectors (coefficient of t^0, t^1)."""
    s0 = int(bil(lb, x, 0)) if False else int((-lb.dot(C).dot(x)) % P)   # (lbar x), even form k = 0: -x^T C y
    s2 = bil(lb, x, 2)
    out = []
    for lam in lam_parts:
        w = wvec(lam)
        v = c0 * s0 * lam % P
        for (a, b), wv in w.items():
            coef = int(s2[a, b]) * int(ETA[a] * ETA[b]) % P
            if coef:
                v = (v + c2 * coef * wv) % P
        out.append(v % P)
    return out


def complement_basis(span_vecs, n_needed, rng):
    """t-independent vectors completing span_vecs (rank r) to a basis: greedy from unit vectors."""
    basis = [v for v in span_vecs]
    out = []
    for i in range(32):
        e = np.zeros(32, dtype=np.int64); e[i] = 1
        cand = basis + out + [e]
        if nmod_mat([list(map(int, v)) for v in cand], P).rank() == len(cand) - (len(span_vecs) - nmod_mat([list(map(int, v)) for v in span_vecs], P).rank()):
            out.append(e)
        if len(out) == n_needed:
            break
    return out


def main():
    t0 = time.time()
    rng = np.random.default_rng(2026112005)
    lb = (K.unit(31) + K.unit(24)) % P
    l0, l1 = line_lambda()
    out = {}
    # gauge spans: rank of {G^a lambda(t)} and valuations
    Ag = np.zeros((KT, 32, 11), dtype=np.int64)
    for a in AX:
        Ag[0, :, a] = G[a].dot(l0) % P; Ag[1, :, a] = G[a].dot(l1) % P
    out['gauge_lambda_valuations'] = smith_valuations(Ag)
    Gl = [G[a].dot(lb) % P for a in AX]
    out['gauge_lbar_rank'] = nmod_mat([list(map(int, v)) for v in Gl], P).rank()
    # x basis: complement of span{G^a lbar}
    span_rank = out['gauge_lbar_rank']
    xs = []
    for i in range(32):
        e = np.zeros(32, dtype=np.int64); e[i] = 1
        cand = Gl + xs + [e]
        if nmod_mat([list(map(int, v)) for v in cand], P).rank() == span_rank + len(xs) + 1:
            xs.append(e)
    assert len(xs) == 23
    res = {}
    for (c0, c2) in ((1, 1), (1, 2), (3, 1)):
        U = np.zeros((KT, 32, 23), dtype=np.int64)
        for j, x in enumerate(xs):
            u0, u1 = u_map(lb, [l0, l1], x, c0, c2)
            U[0, :, j] = u0; U[1, :, j] = u1
        vU = smith_valuations(U)
        # omega slice: 23 random integer covectors (generic, t-independent)
        Om = rng.integers(-5, 6, (23, 32)) % P
        Bm = np.zeros((KT, 23, 23), dtype=np.int64)
        Bm[0] = Om.dot(U[0]) % P; Bm[1] = Om.dot(U[1]) % P
        vB = smith_valuations(Bm)
        # D^I Berezin against 9 constant generic vectors c, and against lambda-built vectors
        Cc = rng.integers(-5, 6, (32, 9)) % P
        Wc = np.zeros((KT, 32, 32), dtype=np.int64)
        Wc[:, :, :23] = U; Wc[0, :, 23:] = Cc
        v_const = sum(smith_valuations(Wc))
        # lambda-built: c_k = LU(abc)^T lambda for 9 random triples ((lambda g^abc D)-type, as in R1)
        trip = [tuple(sorted(rng.choice(11, 3, replace=False))) for _ in range(9)]
        Wl = np.zeros((KT, 32, 32), dtype=np.int64)
        Wl[:, :, :23] = U
        for k, tr in enumerate(trip):
            Wl[0, :, 23 + k] = SF.LU(tr).T.dot(l0) % P; Wl[1, :, 23 + k] = SF.LU(tr).T.dot(l1) % P
        vv = smith_valuations(Wl)
        v_lam3 = 'det identically 0 (these 9 vectors are degenerate modulo T_lambda)' if KT in vv else sum(vv)
        # lambda-built 1-form vectors: G^a G^b ... use (lambda g^a D): LU(a)^T lambda
        Wa = np.zeros((KT, 32, 32), dtype=np.int64)
        Wa[:, :, :23] = U
        for k in range(9):
            Wa[0, :, 23 + k] = SF.LU((k,)).T.dot(l0) % P; Wa[1, :, 23 + k] = SF.LU((k,)).T.dot(l1) % P
        vv = smith_valuations(Wa)
        v_lam1 = 'det identically 0 (these 9 vectors are degenerate modulo T_lambda)' if KT in vv else sum(vv)
        res['c0=%d,c2=%d' % (c0, c2)] = dict(U_valuations_nonzero=[v for v in vU if v], U_order=sum(vU),
                                              detB_order=sum(vB), Dberezin_const_c_minus_7=v_const - 7,
                                              Dberezin_lambda_g3=v_lam3, Dberezin_lambda_g1=v_lam1)
    out['zero_mode_orders'] = res
    # which integrand D-vectors can saturate the 9 normal directions C^32 / T_lambda (generic t and valuations)
    U = np.zeros((KT, 32, 23), dtype=np.int64)
    for j, x in enumerate(xs):
        u0, u1 = u_map(lb, [l0, l1], x); U[0, :, j] = u0; U[1, :, j] = u1
    fams = {
        'lambda g^a D  (G^a lambda)': [(G[a].dot(l0) % P, G[a].dot(l1) % P) for a in AX],
        'lambda g^abc D  (R1, b-type)': [(SF.LU(tr).T.dot(l0) % P, SF.LU(tr).T.dot(l1) % P) for tr in itertools.combinations(AX, 3)],
        'lambda g^ab g^i D  (b0)': [(G[i].dot(G[a]).dot(G[b]).dot(l0) % P, G[i].dot(G[a]).dot(G[b]).dot(l1) % P)
                                    for a, b in itertools.combinations(AX, 2) for i in AX],
    }
    span = {}
    for name, vv in fams.items():
        W = np.zeros((KT, 32, 23 + len(vv)), dtype=np.int64); W[:, :, :23] = U
        for k, (v0, v1) in enumerate(vv):
            W[0, :, 23 + k] = v0; W[1, :, 23 + k] = v1
        Wt = (W[0] + 5 * W[1]) % P
        rk = nmod_mat([list(map(int, r)) for r in Wt], P).rank()
        span[name] = dict(rank_with_T_lambda_generic=rk, normal_directions_reached=rk - 23)
    out['normal_saturation_spans'] = span
    out['prime'] = P; out['seconds'] = round(time.time() - t0, 1)
    print(json.dumps(out, indent=1))
    json.dump(out, open('C0005-zeromodes.json' if P == 1048573 else 'C0005-zeromodes-p2.json', 'w'), indent=1)


if __name__ == '__main__' and len(sys.argv) == 1:
    main()


# ------------------------------------------------------------------ saturation by the actual operator D-vectors
def operator_saturation(seed=5):
    """Valuation (beyond the measure's 7) of det[U | c_1..c_9] on A's line for D-vectors of the actual operators:
    b0 numerator  sum_ab M_ab k_i G^i G^a G^b lambda  (one per cut line, A's cut momenta),
    R1 numerator  (M P - P M)^{ab,cd} (lambda g_bcd D)  (C0003 normalisation; per index a and r-slot),
    both linear in t; eta powers are counted separately (pole orders, C0004)."""
    import C0004_Tcheck as TC
    from C0004_poles import LinePoint
    import C0003_superfields as SF3
    fx, p, k = SF3.line_momenta()
    klow = [SF3.S * np.array(kk, dtype=np.int64) % P for kk in k]
    rng = np.random.default_rng(seed)
    lb = (K.unit(31) + K.unit(24)) % P
    l0, l1 = line_lambda()
    Gl = [G[a].dot(lb) % P for a in AX]
    xs = []
    for i in range(32):
        e = np.zeros(32, dtype=np.int64); e[i] = 1
        cand = Gl + xs + [e]
        if nmod_mat([list(map(int, v)) for v in cand], P).rank() == 9 + len(xs) + 1:
            xs.append(e)
    U = np.zeros((KT, 32, 23), dtype=np.int64)
    for j, x in enumerate(xs):
        u0, u1 = u_map(lb, [l0, l1], x); U[0, :, j] = u0; U[1, :, j] = u1
    pts = [LinePoint(t) for t in (1, 2)]          # LinePoint carries lbar, r-slots; lambda handled explicitly below
    Mu = pts[0].Mu
    GGG = {}

    def b0vec(lam, kl):
        v = np.zeros(32, dtype=np.int64)
        for a, b in itertools.permutations(AX, 2):
            if Mu[a, b] == 0:
                continue
            for i in AX:
                if kl[i]:
                    v = (v + int(Mu[a, b]) * int(kl[i]) % P * (G[i].dot(G[a]).dot(G[b]).dot(lam) % P)) % P
        return v

    def r1vecs(lam):
        pt = pts[0]
        y = formvecs(lam, 3); yl = lowered(y, (0, 1, 2))
        Pu = [lowered(pp, (0, 1)) for pp in pt.Pl]
        out = []
        for s in range(len(Pu)):
            L1u = (np.einsum('ab,cd->abcd', Mu, Pu[s]) - np.einsum('ab,cd->abcd', Pu[s], Mu)) % P
            V = ein([('abcd', L1u), ('bcdZ', yl)], 'aZ')
            out += [V[a] for a in AX]
        return out
    b0_0 = [b0vec(l0, kl) for kl in klow]; b0_1 = [b0vec(l1, kl) for kl in klow]
    r1_0 = r1vecs(l0); r1_1 = r1vecs(l1)

    def det_val(cols0, cols1):
        W = np.zeros((KT, 32, 32), dtype=np.int64); W[:, :, :23] = U
        for kk, (c0, c1) in enumerate(zip(cols0, cols1)):
            W[0, :, 23 + kk] = c0; W[1, :, 23 + kk] = c1
        vv = smith_valuations(W)
        return 'det identically 0 (degenerate modulo T_lambda)' if KT in vv else sum(vv) - 7

    def combos(fam0, fam1, n):
        cs = rng.integers(-5, 6, (n, len(fam0)))
        return ([sum(int(c) * v for c, v in zip(row, fam0)) % P for row in cs],
                [sum(int(c) * v for c, v in zip(row, fam1)) % P for row in cs])
    res = {}
    # rank of each family modulo T_lambda at generic t
    for name, f0, f1 in (('b0 (5 cut momenta)', b0_0, b0_1), ('R1 (11 x 3 r-slots)', r1_0, r1_1)):
        W = np.zeros((32, 23 + len(f0)), dtype=np.int64)
        W[:, :23] = (U[0] + 3 * U[1]) % P
        for kk, (a0, a1) in enumerate(zip(f0, f1)):
            W[:, 23 + kk] = (a0 + 3 * a1) % P
        res[name + ': normal directions reached (generic t)'] = nmod_mat([list(map(int, r)) for r in W], P).rank() - 23
    c0, c1 = combos(r1_0, r1_1, 9)
    res['9 generic R1 combinations: extra t-order'] = det_val(c0, c1)
    c0, c1 = combos(r1_0, r1_1, 4)
    res['5 b0 (cut momenta) + 4 generic R1: extra t-order'] = det_val(b0_0 + c0, b0_1 + c1)
    c0, c1 = combos(r1_0, r1_1, 5)
    a0, a1 = combos(b0_0, b0_1, 4)
    res['4 b0 combinations + 5 generic R1: extra t-order'] = det_val(a0 + c0, a1 + c1)
    return res


if __name__ == '__main__' and len(sys.argv) > 1 and sys.argv[1] == 'ops':
    r = operator_saturation()
    print(json.dumps(r, indent=1))
    json.dump(dict(prime=P, results=r), open('C0005-saturation-ops.json' if P == 1048573 else 'C0005-saturation-ops-p2.json', 'w'), indent=1)
