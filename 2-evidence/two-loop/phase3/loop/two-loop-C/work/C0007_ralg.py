"""C7.1(d) (track C): efficient r-sector by multilinear row replacement over a nilpotent algebra, validated against
the expanded formula (C0007_rsector) and timed.

Rows Theta_b (end of chain) are replaced multilinearly: row_b(eps) = Theta_b + sum_p eps_p sgn_p X_{p,b}, with
X_{p,b} the linear operator of the r-linear operator p for r = e_b (its Wick contractions and Gaussian transport taken
at position p), eps_p commuting with eps_p^2 = 0.  The answer is the eps_1...eps_k coefficient of the bordered
Pfaffian over A_k = F_P[eps]/(eps_p^2).  The constant part is singular (the pi's need the X rows), so a regularisation
zeta Z on the pi-pi block is added and the zeta^0 term recovered by interpolation (degree <= n/2 in zeta).
Pfaffian over A_k: skew Gaussian elimination with unit pivots; algebra product = subset convolution (precomputed
index tables).
"""
import itertools, json, sys, time
import numpy as np
import C0007_wick as W
import C0007_rsector as RS

P = W.P
inv = W.inv


class Alg:
    def __init__(self, k):
        self.k = k
        self.D = 1 << k
        I, J, S = [], [], []
        for s in range(self.D):
            t = s
            while True:
                I.append(t); J.append(s ^ t); S.append(s)
                if t == 0:
                    break
                t = (t - 1) & s
        self.I = np.array(I); self.J = np.array(J); self.S = np.array(S)

    def mul(self, a, b):
        """a, b: (..., D) arrays; subset convolution along the last axis (exact, int64 with mod per product)."""
        prod = (a[..., self.I] * b[..., self.J]) % P
        out = np.zeros(a.shape[:-1] + (self.D,), dtype=np.int64)
        # accumulate by target S (sum of < 3^k terms each < P: use int64, fine for 3^k * P < 9e18)
        np.add.at(out, (Ellipsis, self.S), prod) if False else None
        for s in range(self.D):
            pass
        return self._acc(prod)

    def _acc(self, prod):
        # vectorised accumulation via sorting by S (S is grouped contiguously by construction)
        shp = prod.shape[:-1]
        flat = prod.reshape(-1, prod.shape[-1])
        cs = np.cumsum(flat, axis=1)
        ends = np.flatnonzero(np.r_[self.S[1:] != self.S[:-1], True])
        starts = np.r_[0, ends[:-1] + 1]
        tot = cs[:, ends] - np.where(starts > 0, cs[:, starts - 1], 0)
        return (tot % P).reshape(shp + (self.D,))

    def inv(self, a):
        a0 = int(a[0]) % P
        i0 = inv(a0)
        n = (a * i0) % P
        n[0] = 0
        out = np.zeros(self.D, dtype=np.int64); out[0] = 1
        term = out.copy()
        for _ in range(self.k):
            term = (-self.mul(term, n)) % P
            out = (out + term) % P
        return (out * i0) % P


def pf_alg(A, alg):
    """Pfaffian of an antisymmetric (N, N, D) array over A_k (unit pivots required)."""
    A = A.copy() % P
    N = A.shape[0]
    res = np.zeros(alg.D, dtype=np.int64); res[0] = 1
    sign = 1
    for k in range(0, N, 2):
        cand = [j for j in range(k + 1, N) if A[k, j, 0] % P]
        if not cand:
            return np.zeros(alg.D, dtype=np.int64)        # caller ensures unit pivots exist (regularised)
        piv = cand[0]
        if piv != k + 1:
            A[[k + 1, piv]] = A[[piv, k + 1]]
            A[:, [k + 1, piv]] = A[:, [piv, k + 1]]
            sign = -sign
        p = A[k, k + 1].copy()
        res = alg.mul(res, p)
        ip = alg.inv(p)
        rest = list(range(k + 2, N))
        if not rest:
            break
        # kill A[k, i]: row_i -= c_i row_{k+1}, col likewise;  c_i = A[k,i]/A[k,k+1]
        c = alg.mul(A[k, rest], ip[None, :])                           # (r, D)
        A[rest] = (A[rest] - alg.mul(c[:, None, :], A[k + 1][None, :, :])) % P
        A[:, rest] = (A[:, rest] - alg.mul(A[:, k + 1][:, None, :], c[None, :, :])) % P
        # kill A[k+1, i]: row_i -= d_i row_k, d_i = A[k+1,i]/A[k+1,k]
        ip2 = alg.inv(A[k + 1, k])
        d = alg.mul(A[k + 1, rest], ip2[None, :])
        A[rest] = (A[rest] - alg.mul(d[:, None, :], A[k][None, :, :])) % P
        A[:, rest] = (A[:, rest] - alg.mul(A[:, k][:, None, :], d[None, :, :])) % P
    return (sign * res) % P


def build_alg_matrix(n, kr, T, chain, alg, zeta, Z):
    """bordered matrix over A_k for the regulated r-sector with rows Theta_b + sum_p eps_p sgn_p X_{p b}."""
    D = alg.D
    # c-number operator rows (G-transported), r-linear operators as families X_{p,b}
    Ms = [np.array(o[1], dtype=np.int64) % P for o in chain if o[0] == 'G']
    Mtot = (sum(Ms) % P) if Ms else np.zeros((n, n), dtype=np.int64)

    def transport(i, a, b):
        a = np.array(a, dtype=np.int64) % P
        b = np.array(b, dtype=np.int64) % P
        for o2 in chain[i + 1:]:
            if o2[0] == 'G':
                a = (a + (np.array(o2[1], dtype=object).T.dot(b.astype(object)) % P).astype(np.int64)) % P
        return a, b
    rows = []          # (position, alpha, beta, eps_index or None, b-slot or None)
    odd_before = 0
    rlin = []
    for i, o in enumerate(chain):
        if o[0] == 'L':
            a, b = transport(i, o[1], o[2])
            rows.append(dict(pos=i, a=a, b=b))
            odd_before += 1
        elif o[0] == 'R':
            fam = [transport(i, o[1][bb], o[2][bb]) for bb in range(kr)]
            rlin.append(dict(pos=i, fam=fam, sgn=1))
            odd_before += 1
    kk = len(rlin)
    assert kk == alg.k
    # Theta rows at the end: -T_b (alpha only), position = len(chain)
    end = len(chain)
    ncr = len(rows)
    Nv = 2 * n
    N = Nv + ncr + kr
    A = np.zeros((N, N, D), dtype=np.int64)
    A[:n, :n, 0] = Mtot
    A[n:2 * n, n:2 * n, 0] = (zeta * Z) % P

    def put(i, j, vec):
        A[i, j] = (A[i, j] + vec) % P
        A[j, i] = (A[j, i] - vec) % P

    def cvec(x):
        v = np.zeros(D, dtype=np.int64); v[0] = x % P
        return v
    # c-number rows
    for q, r in enumerate(rows):
        R = Nv + q
        for t in range(n):
            if r['a'][t]:
                put(t, R, cvec(int(r['a'][t])))
            if r['b'][t]:
                put(n + t, R, cvec(int(r['b'][t])))
    for q1 in range(ncr):
        for q2 in range(q1 + 1, ncr):
            c = int(np.dot(rows[q1]['b'].astype(object), rows[q2]['a'].astype(object)) % P)
            if c:
                put(Nv + q1, Nv + q2, cvec(W.CSIGN * c))
    # Theta slots
    for bb in range(kr):
        R = Nv + ncr + bb
        vec_theta = np.zeros((n, D), dtype=np.int64)
        vec_pi = np.zeros((n, D), dtype=np.int64)
        vec_theta[:, 0] = (-np.array(T[bb], dtype=np.int64)) % P
        for p, rl in enumerate(rlin):
            a, b = rl['fam'][bb]
            vec_theta[:, 1 << p] = (vec_theta[:, 1 << p] + rl['sgn'] * a) % P
            vec_pi[:, 1 << p] = (vec_pi[:, 1 << p] + rl['sgn'] * b) % P
        for t in range(n):
            put(t, R, vec_theta[t]); put(n + t, R, vec_pi[t])
        # contractions with c-number rows (operator order): Theta part at the end; X part at position p
        for q, r in enumerate(rows):
            v = np.zeros(D, dtype=np.int64)
            # Theta_b at end: q before -> c = beta_q . alpha_Theta
            v[0] = int(np.dot(r['b'].astype(object), ((-np.array(T[bb], dtype=np.int64)) % P).astype(object)) % P)
            for p, rl in enumerate(rlin):
                a, b = rl['fam'][bb]
                if r['pos'] < rl['pos']:
                    c = int(np.dot(r['b'].astype(object), a.astype(object)) % P)
                    v[1 << p] = (v[1 << p] + rl['sgn'] * c) % P
                else:
                    c = int(np.dot(b.astype(object), r['a'].astype(object)) % P)
                    v[1 << p] = (v[1 << p] - rl['sgn'] * c) % P      # row order: (q, slot) but slot-operator before q
            put(Nv + q, R, (W.CSIGN * v) % P)
    # slot-slot contractions
    for b1 in range(kr):
        for b2 in range(b1 + 1, kr):
            v = np.zeros(D, dtype=np.int64)
            for p1, r1 in enumerate(rlin):
                for p2, r2 in enumerate(rlin):
                    if p1 == p2:
                        continue
                    a1, be1 = r1['fam'][b1]; a2, be2 = r2['fam'][b2]
                    if r1['pos'] < r2['pos']:
                        c = int(np.dot(be1.astype(object), a2.astype(object)) % P)
                        s = 1
                    else:
                        c = int(np.dot(be2.astype(object), a1.astype(object)) % P)
                        s = -1
                    if c:
                        v[(1 << p1) | (1 << p2)] = (v[(1 << p1) | (1 << p2)] + s * r1['sgn'] * r2['sgn'] * c) % P
                # Theta (end) with X at p: X before Theta -> beta_X . alpha_Theta (slot b1 X with slot b2 Theta)
                a1, be1 = r1['fam'][b1]
                c = int(np.dot(be1.astype(object), ((-np.array(T[b2], dtype=np.int64)) % P).astype(object)) % P)
                v[1 << p1] = (v[1 << p1] + r1['sgn'] * c) % P
                a2, be2 = r1['fam'][b2]
                c = int(np.dot(be2.astype(object), ((-np.array(T[b1], dtype=np.int64)) % P).astype(object)) % P)
                v[1 << p1] = (v[1 << p1] - r1['sgn'] * c) % P
            put(Nv + ncr + b1, Nv + ncr + b2, (W.CSIGN * v) % P)
    return A, ncr


def ralg(n, kr, T, chain, zeta_pts=None):
    kk = sum(1 for o in chain if o[0] == 'R')
    alg = Alg(kk)
    rng = np.random.default_rng(1)
    Z = np.zeros((n, n), dtype=np.int64)
    for i in range(n):
        for j in range(i + 1, n):
            v = int(rng.integers(1, P)); Z[i, j] = v; Z[j, i] = (-v) % P
    deg = n // 2
    zs = list(range(1, deg + 2))
    vals = []
    ncr = None
    for z in zs:
        A, ncr = build_alg_matrix(n, kr, T, chain, alg, z, Z)
        pfv = pf_alg(A, alg)
        vals.append(int(pfv[alg.D - 1]))
    # interpolate polynomial in zeta at 0 (Lagrange)
    tot = 0
    for i, zi in enumerate(zs):
        num, den = 1, 1
        for j, zj in enumerate(zs):
            if j != i:
                num = num * (-zj) % P
                den = den * (zi - zj) % P
        tot = (tot + vals[i] * num % P * inv(den)) % P
    m = ncr + kr                                  # rows in the bordered matrix
    s_glob = -1 if (kr * (kr + 1) // 2) % 2 else 1  # fitted against the expanded formula (valid for kr <= n)
    return s_glob * W.kappa(n, m) * tot % P


if __name__ == '__main__':
    rng = np.random.default_rng(9)
    res = []
    for n, kr in ((2, 2), (3, 2), (3, 3), (4, 2), (4, 3), (4, 4), (5, 3), (5, 4)):
        for trial in range(8):
            T = [[int(x) for x in rng.integers(0, P, n)] for _ in range(kr)]
            nR = int(rng.integers(1, min(kr, 4) + 1))
            nL = int(rng.integers(0, 2 * n))
            ch = RS.rand_rchain(n, kr, rng, int(rng.integers(0, 3)), nL, nR)
            e = RS.rsector(n, kr, T, ch)
            f = ralg(n, kr, T, ch)
            ratio = (f * inv(e) % P) if e else None
            res.append(dict(n=n, k=kr, nR=nR, nL=nL, expanded=e, algebra=f,
                            ratio=(1 if ratio == 1 else (-1 if ratio == P - 1 else ratio))))
    nz = [r for r in res if r['expanded'] or r['algebra']]
    bad = [r for r in res if r['expanded'] != r['algebra']]
    print('cases', len(res), 'nonzero', len(nz), 'bad', len(bad))
    for r in bad[:10]:
        print(r)
    # timing at realistic sizes: N = 2n + rows, k nilpotents
    timing = []
    alg_t = {}
    for k in ((2, 4, 6, 8) if P == 1048573 else ()):
        alg = Alg(k)
        N = 120
        A = np.zeros((N, N, alg.D), dtype=np.int64)
        R = rng.integers(0, P, (N, N, alg.D))
        A = (R - np.transpose(R, (1, 0, 2))) % P
        t0 = time.time()
        pf_alg(A, alg)
        timing.append(dict(k=k, N=N, seconds=round(time.time() - t0, 2)))
        print(timing[-1], flush=True)
    json.dump(dict(prime=P, cases=res, bad=len(bad), nonzero=len(nz), timing=timing),
              open('C0007-ralg%s.json' % ('' if P == 1048573 else '-p%d' % P), 'w'), indent=1)
