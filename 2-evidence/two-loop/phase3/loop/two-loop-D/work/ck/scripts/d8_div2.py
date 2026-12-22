"""Track D, INSTR-D-0008 (D8.1 at r^2): b2 - b2^dagger for CK's b, N-part, w.r.t. the unregulated (Lorentz-invariant)
measure on the pure-spinor cone.
CK's b2 = sum_{X,Z} R^{XZ} D_X omega_Z (omega = d/dlambda to the right of all coefficients; C0004_ckb.dn), with the
SOLVED r^2 weights of C0004-ckb.json (T1..T5 = 1/6, 1/21, -3/14, 1/18, 1/2 relative to b1 = 1; the combination whose
omega-slots are tangent).  Moving omega to the left costs the cone divergence of each row:
  b2 - (-b2^dagger) = sum_X div(R^{X.}) D_X  (up to an overall sign convention),
so b2 is N-self-adjoint iff the 32-vector delta2_X = div_cone(R^{X.}) vanishes.
Divergence on the cone: pick 23 pairs S with w^ij = g^ij lambda spanning T_lambda at the base point and 23 coordinates I;
c(lambda) = W_S[I,:]^-1 v[I] solves v = sum_S c_ij w^ij on the cone; div v = sum_S w^ij(c_ij) since div w^ij = 0 for the
Spin-invariant top form.  The lambda-derivatives are exact: eta^3 R is polynomial (fitted with degree <= 6, checked at one more tau) along each line
lambda + tau y; dc = M^-1 (dv[I] - W_S(y)[I,:] c).
Validation (same code path): (a) v = b1's N-vector (r^1; must reproduce delta1 = 0 of d8_bdagger); (b) v = w^kl with
(kl) not in S (must be 0); (c) v = (a.lambda) w^kl (must be a . g^kl lambda); (d) the Euler field v = lambda (a constant);
(e) a second choice of S and I (must agree).
python3 -B d8_div2.py [seed]   (P20 env: prime)"""
import os, sys, json, time, itertools
sys.path.insert(0, os.getcwd())
import numpy as np
from flint import nmod_mat
from C0004_bghost import *
import C0004_ckb as CK
from C0005_bcheck import XPoint

W2 = {'T1': (1, 6), 'T2': (1, 21), 'T3': (-3, 14), 'T4': (1, 18), 'T5': (1, 2)}      # C0004-ckb.json r2 null space
PAIRS = [(i, j) for i in AX for j in AX if i < j]


def rank(rows):
    return nmod_mat([[int(x) % P for x in r] for r in rows], P).rank() if rows else 0


def choose_S(w, order):
    S, cols = [], []
    for (i, j) in order:
        cand = cols + [w[i, j] % P]
        if rank(cand) == len(cand):
            S.append((i, j)); cols = cand
        if len(S) == 23:
            break
    assert len(S) == 23
    return S


def choose_I(Wmat, order):
    I = []
    for x in order:
        cand = I + [x]
        if rank([Wmat[y] for y in cand]) == len(cand):
            I = cand
        if len(I) == 23:
            break
    assert len(I) == 23
    return I


def solve(M, b):
    """M (23x23) x = b (23 x n) mod P"""
    A = nmod_mat([[int(x) for x in r] for r in M], P)
    B = nmod_mat([[int(x) for x in r] for r in b], P)
    X = A.solve(B)
    return np.array([[int(X[i, j]) for j in range(X.ncols())] for i in range(X.nrows())], dtype=np.int64)


def lag_deriv0(xs, ys):
    tot = 0
    for a, (xa, ya) in enumerate(zip(xs, ys)):
        den = 1
        for b, xb in enumerate(xs):
            if b != a:
                den = den * (xa - xb) % P
        others = [xb for b, xb in enumerate(xs) if b != a]
        ds = 0
        for c in range(len(others)):
            pr = 1
            for d, xd in enumerate(others):
                if d != c:
                    pr = pr * (-xd) % P
            ds = (ds + pr) % P
        tot = (tot + ya * ds % P * inv(den)) % P
    return tot


def lag_eval(xs, ys, x):
    tot = 0
    for a, (xa, ya) in enumerate(zip(xs, ys)):
        num, den = 1, 1
        for b, xb in enumerate(xs):
            if b != a:
                num = num * (x - xb) % P; den = den * (xa - xb) % P
        tot = (tot + ya * num % P * inv(den)) % P
    return tot


def field_b2(pt):
    R = 0
    for n, f, _, _ in CK.TS:
        a, b = W2[n]
        R = (R + a * inv(b) % P * CK.dn(c_term(pt, f, 2, [0, 1]))) % P
    return R                                                   # rows X (D), columns Z (omega)


def field_b1N(pt):
    A, u = CK.b1_ops(pt, c_term(pt, CK.b1_piece, 1, [0]))
    return u.reshape(1, 32) % P


def deriv_along(fieldfn, lam, lb, sl, k, y, epow, deg):
    """d/dtau field(lambda + tau y) at 0, exactly: eta^epow * field is a polynomial of degree <= deg in tau."""
    taus, vals, etas = [], [], []
    tau = 0
    while len(taus) < deg + 2:
        pt = XPoint((lam + tau * y) % P, lb, sl, k)
        if pt.eta:
            f = fieldfn(pt)
            taus.append(tau); vals.append(f * pow(pt.eta, epow, P) % P); etas.append(pt.eta)
        tau += 1
    assert taus[0] == 0
    n = vals[0].size
    flat = [v.reshape(-1) for v in vals]
    d = np.zeros(n, dtype=np.int64)
    for c in range(n):
        ys = [int(f[c]) for f in flat]
        if lag_eval(taus[:deg + 1], ys[:deg + 1], taus[deg + 1]) != ys[deg + 1]:
            raise RuntimeError('degree > %d' % deg)
        d[c] = lag_deriv0(taus[:deg + 1], ys[:deg + 1])
    de = lag_deriv0(taus[:3], etas[:3])
    e0 = etas[0]; ie = inv(e0)
    N0 = flat[0]
    out = (d * pow(ie, epow, P) - epow * de % P * pow(ie, epow + 1, P) % P * N0) % P
    return out.reshape(vals[0].shape)


def cone_div(fieldfn, lam, lb, sl, k, epow, deg, S, I):
    """divergence (per row) of the tangent vector fields given by the rows of fieldfn (n x 32)."""
    pt0 = XPoint(lam, lb, sl, k)
    w = pt0.w % P
    WS = np.stack([w[i, j] for (i, j) in S], axis=1)          # 32 x 23
    M = WS[I, :]
    v0 = fieldfn(pt0) % P                                      # n x 32
    c0 = solve(M, v0[:, I].T)                                 # 23 x n
    resid = (WS.dot(c0) - v0.T) % P                            # tangency / span check
    tangent_ok = not np.any(resid)
    tot = np.zeros(v0.shape[0], dtype=np.int64)
    for s_idx, (i, j) in enumerate(S):
        y = w[i, j]
        dv = deriv_along(fieldfn, lam, lb, sl, k, y, epow, deg)          # n x 32
        wy = formvecs(y, 2) % P
        dWS = np.stack([wy[a, b] for (a, b) in S], axis=1)
        rhs = (dv[:, I].T - dWS[I, :].dot(c0)) % P              # 23 x n
        dc = solve(M, rhs)
        tot = (tot + dc[s_idx]) % P
    return tot, tangent_ok


if __name__ == '__main__':
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    pt = Point(seed)
    lam, lb, sl, k = pt.lam, pt.lb, pt.sl[:2], pt.k
    w = pt.w % P
    rng = np.random.default_rng(seed + 1000)
    S1 = choose_S(w, PAIRS); I1 = choose_I(np.stack([w[i, j] for (i, j) in S1], axis=1), list(range(32)))
    order2 = [PAIRS[x] for x in rng.permutation(len(PAIRS))]
    S2 = choose_S(w, order2); I2 = choose_I(np.stack([w[i, j] for (i, j) in S2], axis=1), [int(x) for x in rng.permutation(32)])
    out = {'prime': P, 'seed': seed, 'S1': S1, 'S2': S2}
    t0 = time.time()
    # validations
    kl = next(p for p in PAIRS if p not in S1)
    a = rng.integers(0, P, 32)
    wkl = lambda p: formvecs(p.lam, 2)[kl[0], kl[1]].reshape(1, 32) % P
    d_b, ok_b = cone_div(wkl, lam, lb, sl, k, 0, 1, S1, I1)
    awkl = lambda p: (int(np.dot(a.astype(object), p.lam.astype(object)) % P) * formvecs(p.lam, 2)[kl[0], kl[1]]).reshape(1, 32) % P
    d_c, ok_c = cone_div(awkl, lam, lb, sl, k, 0, 2, S1, I1)
    pred_c = int(np.dot(a.astype(object), (w[kl[0], kl[1]]).astype(object)) % P)
    eul = lambda p: p.lam.reshape(1, 32) % P
    d_d1, ok_d = cone_div(eul, lam, lb, sl, k, 0, 1, S1, I1)
    d_d2, _ = cone_div(eul, lam, lb, sl, k, 0, 1, S2, I2)
    out['valid_w_kl'] = dict(kl=kl, div=int(d_b[0]), zero=int(d_b[0]) == 0, tangent=ok_b)
    out['valid_a_lambda_w_kl'] = dict(div=int(d_c[0]), predicted=pred_c, match=int(d_c[0]) == pred_c)
    out['euler'] = dict(div_S1=rat(int(d_d1[0])), div_S2=rat(int(d_d2[0])), tangent=ok_d)
    print('validations', json.dumps({k_: out[k_] for k_ in ('valid_w_kl', 'valid_a_lambda_w_kl', 'euler')}), round(time.time() - t0, 1), flush=True)
    t0 = time.time()
    d1, ok1 = cone_div(field_b1N, lam, lb, sl, k, 2, 4, S1, I1)
    out['b1_N_div'] = dict(div=int(d1[0]), zero=int(d1[0]) == 0, tangent=ok1, seconds=round(time.time() - t0, 1))
    print('b1', out['b1_N_div'], flush=True)
    t0 = time.time()
    d2, ok2 = cone_div(field_b2, lam, lb, sl, k, 3, 6, S1, I1)
    out['b2_delta2'] = dict(nonzero_components=int(np.count_nonzero(d2)), tangent=ok2, seconds=round(time.time() - t0, 1),
                            values=[int(x) for x in d2])
    print('b2 S1', out['b2_delta2']['nonzero_components'], ok2, out['b2_delta2']['seconds'], flush=True)
    t0 = time.time()
    d2b, _ = cone_div(field_b2, lam, lb, sl, k, 3, 6, S2, I2)
    out['b2_delta2_S2_agrees'] = bool(not np.any((d2b - d2) % P))
    print('b2 S2 agrees', out['b2_delta2_S2_agrees'], round(time.time() - t0, 1), flush=True)
    json.dump(out, open(os.environ.get('OUT', 'd8_div2.json'), 'w'), indent=1)
