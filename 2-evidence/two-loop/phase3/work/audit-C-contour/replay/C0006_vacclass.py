"""C6.2(d) (track C): H^3 of the 11D q-vacuum, theta_k-independent sector in the SO(9)-singlet blocks, by evaluation
on random pure spinors (exact mod P; Schwartz-Zippel), with blocked modular elimination in float64 (exact: P^2 * 256 <
2^53).  H^3_w = rank(ev_3) - rank(ev_4 o d_3) - rank(ev_3 o d_2), where ev_n evaluates the polynomial coefficient of each
thetat-monomial at as many random cone points as there are ambient degree-n monomials of that weight (so ev_n is injective
on C[cone]_n of that weight).  Blocks: w = (w0, 0, 0, 0, 4) (the q-vacuum carries weight (0,0,0,4) in modes 1-4, so an
SO(9)-singlet D-class lives there).  The script also reports the other blocks requested on the command line.
"""
import os as _os, sys
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import json, time
import numpy as np
import C0006_halfsusy11 as H
import C0003_superfields as SF

P = H.P


def rank_modp(A):
    """rank of an integer matrix mod P (A: int64 array, entries in [0,P)), blocked elimination in float64."""
    A = np.array(A, dtype=np.float64)
    m, n = A.shape
    r = 0
    col = 0
    PB = 128
    while col < n and r < m:
        c1 = min(n, col + PB)
        # unblocked elimination on the panel A[r:, col:c1], tracking the row operations implicitly by applying them
        # to the whole remaining rows of the panel; then update the trailing columns with one matmul.
        panel = A[r:, col:c1].copy()
        rows_piv = []
        Ured = []
        prow_list = []
        # Gaussian elimination within the panel (rows r..m-1)
        mloc = panel.shape[0]
        perm = np.arange(mloc)
        k = 0
        for c in range(c1 - col):
            if k >= mloc:
                break
            nz = np.nonzero(panel[k:, c])[0]
            if len(nz) == 0:
                continue
            p = k + nz[0]
            if p != k:
                panel[[k, p]] = panel[[p, k]]
                perm[[k, p]] = perm[[p, k]]
            piv = int(panel[k, c])
            ip = pow(piv, P - 2, P)
            panel[k] = np.fmod(panel[k] * ip, P)
            colv = panel[k + 1:, c].copy()
            nzr = np.nonzero(colv)[0]
            if len(nzr):
                panel[k + 1 + nzr] = np.fmod(panel[k + 1 + nzr] - np.outer(colv[nzr], panel[k]), P)
                panel[k + 1 + nzr] = np.where(panel[k + 1 + nzr] < 0, panel[k + 1 + nzr] + P, panel[k + 1 + nzr])
            k += 1
        if k == 0:
            col = c1
            continue
        # pivot rows (in original order of A[r:]) = perm[:k]; reorder A rows so that pivots come first
        sub = A[r:]
        sub = sub[perm]
        # reduce pivot block rows to echelon on the trailing part: solve with the panel's pivot rows
        # Compute X = inverse of the k x k pivot submatrix (in panel columns that held pivots) applied to pivot rows.
        pcols = []
        kk = 0
        for c in range(c1 - col):
            if kk < k and panel[kk, c] == 1 and np.all(panel[kk, :c] == 0):
                pcols.append(c); kk += 1
        Pk = sub[:k, col:c1][:, pcols]                    # k x k (original values, permuted rows)
        # invert Pk mod P via the flint matrix (k <= 128)
        from flint import nmod_mat
        Pm = nmod_mat([[int(x) for x in row] for row in Pk], P)
        Pinv = np.array([[int(Pm.inv()[i, j]) for j in range(k)] for i in range(k)], dtype=np.float64) if k else None
        T = sub[:k, col:]                                  # pivot rows, columns from col on
        Tn = np.fmod(Pinv.dot(T), P)                       # k x (n-col), identity on pcols
        rest = sub[k:]
        coef = rest[:, col:c1][:, pcols]                   # (m-r-k) x k
        upd = np.fmod(coef.dot(Tn), P)
        rest[:, col:] = np.fmod(rest[:, col:] - upd, P)
        rest[:, col:] = np.where(rest[:, col:] < 0, rest[:, col:] + P, rest[:, col:])
        A = np.concatenate([A[:r], sub[:k], rest], axis=0)
        r += k
        col = c1
    return r


def cone_points(n, seed, nfac=48):
    """Zariski-dense samples of the 11D pure spinor cone mod P: e_0 + c e_7 moved by nfac random Spin(11) unipotents
    1 + c w_i w_j (Spin(10)) and 1 + c w_i G^10, with c uniform in F_P (C0003's randpure uses 10 small-integer
    factors, which is enough for pointwise genericity but not for polynomial identities)."""
    import C0002_kernels as K0
    rng = np.random.default_rng(seed)
    I32 = np.eye(32, dtype=np.int64)
    G10 = K0.G[10].astype(np.int64)
    Wt = [K0.witt(i).astype(np.int64) % P for i in range(10)]
    out = []
    for _ in range(n):
        v = (K0.unit(0) + int(rng.integers(1, P)) * K0.unit(7)) % P
        for t in range(nfac):
            c = int(rng.integers(1, P))
            kind = rng.integers(3)
            if kind == 2:
                U = (I32 + c * (Wt[int(rng.integers(10))].dot(G10) % P)) % P
            else:
                i, j = sorted(rng.choice(5, 2, replace=False))
                off = 0 if kind == 0 else 5
                U = (I32 + c * (Wt[int(i) + off].dot(Wt[int(j) + off]) % P)) % P
            v = U.dot(v) % P
        out.append(v)
    return out


def monval(m, lam):
    v = 1
    for x in m:
        v = v * int(lam[x]) % P
    return v


def block(w, pts):
    t0 = time.time()
    w1 = H.add(w, H.DW)
    w0 = H.sub(w, H.DW)
    X3 = H.basis(3, w)
    X2 = H.basis(2, w0)
    M3, M4 = H.monos(3), H.monos(4)
    # number of evaluation points per target subset = number of ambient monomials of the needed weight
    def npts(n, S, ww):
        return len(H.monos(n).get(H.sub(ww, H.SW[S]), []))
    # ---- ev_3 rank: block diagonal over S
    r_ev3 = 0
    for S in H.SUBS:
        ms = M3.get(H.sub(w, H.SW[S]), [])
        if not ms:
            continue
        E = np.array([[monval(m, pts[p]) for m in ms] for p in range(len(ms))], dtype=np.int64)
        r_ev3 += rank_modp(E)
    # ---- ev_4 o d_3
    rows4 = {}
    for S in H.SUBS:
        k = npts(4, S, w1)
        if k:
            rows4[S] = k
    rowoff, off = {}, 0
    for S, k in rows4.items():
        rowoff[S] = off; off += k
    E4 = np.zeros((off, len(X3)), dtype=np.int64)
    for ci, (S, m) in enumerate(X3):
        for (S2, m2), c in H.d_apply(S, m).items():
            o = rowoff[S2]
            for p in range(rows4[S2]):
                E4[o + p, ci] = (E4[o + p, ci] + c * monval(m2, pts[p])) % P
    t1 = time.time()
    r_d3 = rank_modp(E4)
    t2 = time.time()
    # ---- ev_3 o d_2
    rows3 = {}
    for S in H.SUBS:
        k = npts(3, S, w)
        if k:
            rows3[S] = k
    rowoff, off = {}, 0
    for S, k in rows3.items():
        rowoff[S] = off; off += k
    E3 = np.zeros((off, max(1, len(X2))), dtype=np.int64)
    for ci, (S, m) in enumerate(X2):
        for (S2, m2), c in H.d_apply(S, m).items():
            o = rowoff[S2]
            for p in range(rows3[S2]):
                E3[o + p, ci] = (E3[o + p, ci] + c * monval(m2, pts[p])) % P
    r_d2 = rank_modp(E3) if len(X2) else 0
    h = r_ev3 - r_d3 - r_d2
    return dict(weight=list(w), X3=len(X3), X2=len(X2), rows_d3=int(E4.shape[0]), rank_ev3=r_ev3, rank_d3=r_d3,
                rank_d2=r_d2, H3=h, seconds=round(time.time() - t0, 1), elim_seconds=round(t2 - t1, 1))


if __name__ == '__main__':
    # sanity of rank_modp against flint on a random matrix
    from flint import nmod_mat
    rng = np.random.default_rng(1)
    A = rng.integers(0, P, (300, 200)); A[:, 150:] = (A[:, :50].dot(rng.integers(0, 5, (50, 50)))) % P
    assert rank_modp(A) == nmod_mat(A.tolist(), P).rank() == 150
    t0 = time.time()
    maxpts = max(len(v) for v in H.monos(4).values())
    pts = cone_points(maxpts, 2026112006)
    print('points', len(pts), round(time.time() - t0, 1), flush=True)
    ws = [tuple(int(x) for x in a.split(',')) for a in sys.argv[1:]] or [(1, 0, 0, 0, 4), (-1, 0, 0, 0, 4)]
    out = []
    for w in ws:
        res = block(w, pts)
        print(res, flush=True)
        out.append(res)
    json.dump(dict(prime=P, blocks=out), open('C0006-vacclass%s.json' % H.SUF, 'w'), indent=1)
