"""C6.2(b) (track C): 10D control.  Do theta_k-independent (q_u-annihilated) representatives with full lambda-dependence
exist for a massless plane wave of 10D SYM (ghost number 1)?

10D from A's 11D frame: Weyl spinors = G^10-eigenspace (+1) of the 32 coordinates (G^10 is diagonal +-1); the ten
symmetric bilinears B^m = (C G^m) restricted to V+; 10D pure lambda: lambda B^m lambda = 0.  Null k = (k_0, k_5) = (1, 1)
(metric diag S: S_00 = 1, S_55 = -1).  K = B^0 + B^5 (rank 8).  Basis of V+: ker K (u_1..8) + split complement (e_j, f_j),
K(e_i, f_j) = delta_ij, K(e,e) = K(f,f) = 0 (j = 1..4).  On theta_k-independent functions in the q-vacuum
F = exp(-1/2 theta^j thetat^j) G(thetat), Q = lambda D acts as  d = sum_j ( -x_j thetat^j + y_j d/dthetat^j ),
x_j = lambda^(e_j), y_j = lambda^(f_j) (coordinates of lambda in that basis).  Coefficient ring: C[lambda]/(10 quadrics).
Computes H^1 (ghost number 1) and H^0, H^2 exactly mod P.  A strict q-covariant (Gaussian) representative exists iff the
vacuum sector has the physical class (expected H^1 = 1 in that case).
"""
import os as _os, sys
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import itertools, json
import numpy as np
import C0002_kernels as K0
from flint import nmod_mat

P = int(_os.environ.get('C6_PRIME', '1048573'))
SUF = '' if P == 1048573 else '-p%d' % P
inv = lambda a: pow(int(a) % P, P - 2, P)
G = [g.astype(np.int64) for g in K0.G]
C = K0.C.astype(np.int64)
d10 = np.diag(G[10])
Vp = [i for i in range(32) if d10[i] == 1]
NV = len(Vp)
B = [C.dot(G[m])[np.ix_(Vp, Vp)] % P for m in range(10)]


def nullspace(M):
    """basis of the right null space of M (rows x cols) mod P."""
    A = nmod_mat([[int(x) % P for x in r] for r in M], P)
    R, rk = A.rref()
    ncol = M.shape[1]
    piv = [next(j for j in range(ncol) if int(R[i, j])) for i in range(rk)]
    free = [j for j in range(ncol) if j not in piv]
    out = []
    for f in free:
        v = np.zeros(ncol, dtype=np.int64); v[f] = 1
        for i, pj in enumerate(piv):
            v[pj] = (-int(R[i, f])) % P
        out.append(v)
    return out


def rank(M):
    if len(M) == 0:
        return 0
    return nmod_mat([[int(x) % P for x in r] for r in M], P).rank()


def split_basis(Km, half):
    """basis u (kernel), e_j, f_j (j < half) with K(e_i, f_j) = delta_ij, K(e,e) = K(f,f) = 0."""
    n = Km.shape[0]
    ker = nullspace(Km)
    # complement: greedy unit vectors
    comp = []
    for i in range(n):
        v = np.zeros(n, dtype=np.int64); v[i] = 1
        if rank(np.array(ker + comp + [v])) == len(ker) + len(comp) + 1:
            comp.append(v)
    assert len(comp) == n - len(ker)
    # symplectic-like (here symmetric) Witt basis of the nondegenerate form on comp: find isotropic e's and dual f's
    W = np.array(comp)                       # rows
    Kc = W.dot(Km).dot(W.T) % P              # Gram matrix
    m = Kc.shape[0]
    # Witt decomposition over F_p (sqrt(-1) exists): Gram-Schmidt to an orthogonal basis, then pair g, h -> (g + i h), (g - i h)
    basis = [W[i] for i in range(m)]
    orth = []
    rem = list(basis)
    while rem:
        v = rem.pop(0)
        for o, no in orth:
            c = int(v.dot(Km).dot(o) % P) * inv(no) % P
            v = (v - c * o) % P
        nv = int(v.dot(Km).dot(v) % P)
        if nv == 0:
            # find another vector to fix
            for idx, w in enumerate(rem):
                if int(v.dot(Km).dot(w) % P):
                    v = (v + w) % P
                    nv = int(v.dot(Km).dot(v) % P)
                    if nv:
                        break
            assert nv, 'isotropic trouble'
        orth.append((v, nv))
    # sqrt(-1) mod P
    ii = next(pow(g, (P - 1) // 4, P) for g in range(2, 100) if pow(pow(g, (P - 1) // 4, P), 2, P) == P - 1)
    es, fs = [], []
    for t in range(half):
        (g, ng), (h, nh) = orth[2 * t], orth[2 * t + 1]
        # rescale to norm 1: need sqrt(ng), sqrt(nh); instead build e = g + c h with K(e,e) = ng + c^2 nh = 0
        r = (-ng) * inv(nh) % P
        c = None
        # sqrt of r mod P (P = 1 mod 4: Tonelli-Shanks)
        c = tonelli(r)
        assert c is not None, 'no sqrt'
        e = (g + c * h) % P
        f = (g - c * h) % P
        kef = int(e.dot(Km).dot(f) % P)
        f = f * inv(kef) % P
        es.append(e); fs.append(f)
    return ker, es, fs


def tonelli(n):
    n %= P
    if n == 0:
        return 0
    if pow(n, (P - 1) // 2, P) != 1:
        return None
    q, s = P - 1, 0
    while q % 2 == 0:
        q //= 2; s += 1
    z = next(z for z in range(2, P) if pow(z, (P - 1) // 2, P) == P - 1)
    m, c, t, r = s, pow(z, q, P), pow(n, q, P), pow(n, (q + 1) // 2, P)
    while t != 1:
        i, tt = 0, t
        while tt != 1:
            tt = tt * tt % P; i += 1
        b = pow(c, 1 << (m - i - 1), P)
        m, c, t, r = i, b * b % P, t * b * b % P, r * b % P
    return r


def main():
    Km = (B[0] + B[5]) % P                      # k_0 = k_5 = 1 (lower), null
    rkK = rank(Km)
    ker, es, fs = split_basis(Km, (NV - rkK // 1) // 2 if False else rkK // 2)
    half = len(es)
    basis = np.array(list(ker) + es + fs).T % P            # columns: u..., e..., f...
    Binv = np.array([[int(x) for x in row] for row in nmod_mat([[int(x) for x in r] for r in basis], P).inv().tolist()]) \
        if False else None
    M = nmod_mat([[int(x) for x in r] for r in basis], P).inv()
    Binv = np.array([[int(M[i, j]) for j in range(NV)] for i in range(NV)], dtype=np.int64)
    # coordinate linear forms: lambda^(b) = (Binv lambda)_b ; x_j = row (len(ker)+j), y_j = row (len(ker)+half+j)
    xs = [Binv[len(ker) + j] for j in range(half)]
    ys = [Binv[len(ker) + half + j] for j in range(half)]
    # polynomial spaces: degree n monomials in 16 vars
    nvar = NV
    mon = {n: list(itertools.combinations_with_replacement(range(nvar), n)) for n in range(4)}
    midx = {n: {m: i for i, m in enumerate(mon[n])} for n in mon}
    # quadrics (lambda B^m lambda) as degree-2 vectors
    quads = []
    for m in range(10):
        v = np.zeros(len(mon[2]), dtype=np.int64)
        for a in range(nvar):
            for b in range(nvar):
                c = int(B[m][a, b])
                if c:
                    v[midx[2][tuple(sorted((a, b)))]] = (v[midx[2][tuple(sorted((a, b)))]] + c) % P
        quads.append(v)
    # Lambda(thetat): subsets of range(half)
    subs = [s for r in range(half + 1) for s in itertools.combinations(range(half), r)]
    sidx = {s: i for i, s in enumerate(subs)}

    def mulpoly(lin, mono_n, n):
        """linear form (vector over vars) times monomial (tuple) -> dict over degree n+1 monomials."""
        out = {}
        for a in range(nvar):
            if lin[a] % P:
                m2 = tuple(sorted(mono_n + (a,)))
                out[m2] = (out.get(m2, 0) + int(lin[a])) % P
        return out

    def dmat(n):
        """matrix of d: Lambda (x) Sym^n -> Lambda (x) Sym^{n+1} (ambient), rows = target coords, cols = source basis."""
        rows = len(subs) * len(mon[n + 1]); cols = len(subs) * len(mon[n])
        Mx = np.zeros((rows, cols), dtype=np.int64)
        for si, s in enumerate(subs):
            for mi, mo in enumerate(mon[n]):
                col = si * len(mon[n]) + mi
                for j in range(half):
                    # - x_j thetat^j
                    if j not in s:
                        s2 = tuple(sorted(s + (j,)))
                        sign = (-1) ** sum(1 for t in s if t < j)
                        for m2, c in mulpoly(xs[j], mo, n).items():
                            r = sidx[s2] * len(mon[n + 1]) + midx[n + 1][m2]
                            Mx[r, col] = (Mx[r, col] - sign * c) % P
                    # + y_j d/dthetat^j
                    if j in s:
                        pos = s.index(j)
                        s2 = tuple(t for t in s if t != j)
                        sign = (-1) ** pos
                        for m2, c in mulpoly(ys[j], mo, n).items():
                            r = sidx[s2] * len(mon[n + 1]) + midx[n + 1][m2]
                            Mx[r, col] = (Mx[r, col] + sign * c) % P
        return Mx

    def ideal_gens(n):
        """generators of Lambda (x) I_{n} in ambient degree n coordinates (n = 2: quadrics; n = 3: quadrics x vars)."""
        gens = []
        if n == 2:
            polys = quads
        elif n == 3:
            polys = []
            for q in quads:
                for a in range(nvar):
                    v = np.zeros(len(mon[3]), dtype=np.int64)
                    for mi, mo in enumerate(mon[2]):
                        if q[mi]:
                            m3 = tuple(sorted(mo + (a,)))
                            v[midx[3][m3]] = (v[midx[3][m3]] + q[mi]) % P
                    polys.append(v)
        else:
            polys = []
        for si in range(len(subs)):
            for pv in polys:
                g = np.zeros(len(subs) * len(mon[n]), dtype=np.int64)
                g[si * len(mon[n]):(si + 1) * len(mon[n])] = pv
                gens.append(g)
        return gens

    res = {}
    d0 = dmat(0)                                    # C_0 -> C_1 (no relations in degree 1)
    r0 = rank(d0.T)
    # H^1: ker(d_1 mod I_2) / im d_0
    d1 = dmat(1)
    I2 = ideal_gens(2)
    aug = np.concatenate([d1, np.array(I2).T % P], axis=1)
    nul_aug = aug.shape[1] - rank(aug.T)
    nul_I2 = len(I2) - rank(np.array(I2))
    ker1 = nul_aug - nul_I2
    res['H0'] = len(subs) - r0
    res['H1'] = ker1 - r0
    # H^2: ker(d_2 mod I_3) on C_2 = Sym^2/I_2, minus rank of d_1 mod I_2
    rank_d1_mod = rank(np.concatenate([d1, np.array(I2).T % P], axis=1).T) - rank(np.array(I2))
    d2 = dmat(2)
    I3 = ideal_gens(3)
    # source: Lambda (x) Sym^2 modulo Lambda (x) I_2 ; kernel of d2 into (Lambda x Sym^3)/(Lambda x I_3)
    aug2 = np.concatenate([d2, np.array(I3).T % P], axis=1)
    nul2 = aug2.shape[1] - rank(aug2.T)
    nulI3 = len(I3) - rank(np.array(I3))
    ker2_ambient = nul2 - nulI3                     # includes Lambda (x) I_2 (which maps into I_3)
    ker2 = ker2_ambient - rank(np.array(I2))
    res['H2'] = ker2 - rank_d1_mod
    res['dims'] = dict(rank_K=rkK, kernel=len(ker), half=half, C1=len(subs) * nvar,
                       C2=len(subs) * (len(mon[2]) - rank(np.array(quads))))
    print(json.dumps(res, indent=1))
    json.dump(dict(prime=P, result=res), open('C0006-halfsusy10%s.json' % SUF, 'w'), indent=1)


if __name__ == '__main__':
    main()
