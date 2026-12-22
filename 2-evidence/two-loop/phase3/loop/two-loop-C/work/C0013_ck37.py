"""C13.1 (track C): CK's eta-smoothing (1212.5175 eqs. 3.2-3.7) on our normal line.

Part 1 (exact, mod p): transcription checks of the projector (3.4) and the translated spinor (3.5).
  (3.4)  P = 1 - (1/4a)(g_a fb)(l g^a) - (1/2ab)(g_a fb)(l g^ai l)(fb g_bi fb)(l g^b) + (3/4ab)(g_[ij fb)(fb g_kl] fb)(l g^ij l)(l g^kl)
         a = (l fb), b = (l g_ab l)(fb g^ab fb).
  Checks: P^2 = P, rank 23, P v = v on tangent vectors (l g^c v = 0), image of 1 - P = span(g_a fb).
  (3.5)  l' = mu - (1/2) Pperp(mu, fb) mu, mu = l + eps:  is l' pure?
Spinor conventions (C0003): {G_a, G_b} = 2 S_ab; (x g^{a..} y) = x^T C G^{a..} y; metric for raising/lowering: SIG * S
(SIG = +1 or -1, both tried: the transcription must work for one of them).
"""
import os as _os, sys, itertools, json, time
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import numpy as np
import C0003_superfields as SF
from C0004_bghost import P, inv

G = SF.G; C = SF.C; S = np.array(SF.S, dtype=np.int64); AX = range(11)
I32 = np.eye(32, dtype=np.int64)
G2 = {(i, j): (G[i].dot(G[j]) % P if i != j else np.zeros((32, 32), dtype=np.int64)) for i in AX for j in AX}


def m(x):
    return np.asarray(x, dtype=object) % P


def bil1(x, y):          # (x g^a y), a = 0..10
    return [int(m(x).dot(m(C.dot(G[a]))).dot(m(y)) % P) for a in AX]


def bil2(x, y):          # (x g^ab y) antisymmetric [a][b]
    return [[int(m(x).dot(m(C.dot(G2[(a, b)]))).dot(m(y)) % P) for b in AX] for a in AX]


def covec1(x):           # (x g^a)_beta  = (x^T C G^a)_beta
    return [m(m(x).dot(m(C.dot(G[a])))) for a in AX]


def covec2(x):           # (x g^ab)_beta
    return [[m(m(x).dot(m(C.dot(G2[(a, b)])))) for b in AX] for a in AX]


def projector(l, fb, SIG, coef=(-1, 4, -1, 2, 3, 4)):
    """P^alpha_beta from (3.4); indices lowered with g_ab = SIG*S_ab (diagonal)."""
    g = [SIG * int(S[a]) for a in AX]
    al = int(m(l).dot(m(C)).dot(m(fb)) % P)
    L2, F2 = bil2(l, l), bil2(fb, fb)
    be = sum(L2[a][b] * F2[a][b] * g[a] * g[b] for a in AX for b in AX) % P
    gfb = [m(G[a].dot(fb)) * g[a] % P for a in AX]                          # (g_a fb)^alpha (lower a)
    lg = covec1(l)                                                          # (l g^a)_beta
    T1 = sum(np.outer(gfb[a], lg[a]) for a in AX) % P
    # (g_a fb)(l g^ai l)(fb g_bi fb)(l g^b): lower i on fb-bilinear and b on fb-bilinear
    T2 = np.zeros((32, 32), dtype=object)
    for a in AX:
        for b in AX:
            cab = sum(L2[a][i] * F2[b][i] * g[b] * g[i] for i in AX) % P
            if cab:
                T2 = (T2 + cab * np.outer(gfb[a], lg[b])) % P
    # (g_[ij fb)(fb g_kl] fb)(l g^ij l)(l g^kl): antisymmetrise over ijkl
    lg2 = covec2(l)
    gij = {(i, j): m(G2[(i, j)].dot(fb)) * g[i] * g[j] % P for i in AX for j in AX}
    T3 = np.zeros((32, 32), dtype=object)
    for idx in itertools.combinations(AX, 4):
        # direct: sum over ordered (i,j,k,l) of distinct indices of A[X]_{ijkl} (l g^ij l)(l g^kl)
        Xs = {}
        for p in itertools.permutations(range(4)):
            i, j, k, l_ = (idx[q] for q in p)
            Xs[p] = SF.psign(list(p)) * gij[(i, j)] * (F2[k][l_] * g[k] * g[l_] % P) % P
        AXv = sum(Xs.values()) % P                                           # 24 * A[X]_{idx in given order}
        for p in itertools.permutations(range(4)):
            i, j, k, l_ = (idx[q] for q in p)
            Ycov = L2[i][j] * lg2[k][l_] % P
            T3 = (T3 + SF.psign(list(p)) * np.outer(AXv, Ycov)) % P
    T3 = T3 * inv(24) % P
    c1, d1, c2, d2, c3, d3 = coef
    Pm = (m(I32) + c1 * inv(d1 * al) * T1 + c2 * inv(d2 * al * be % P) * T2 + c3 * inv(d3 * al * be % P) * T3) % P
    return Pm, al, be


def rank(M):
    from flint import nmod_mat
    return nmod_mat([[int(x) for x in row] for row in M], P).rank()


def tangent_basis(l):
    """kernel of v -> (l g^c v), c = 0..10."""
    from C0011_contour import nullspace
    rows = [[int(x) for x in covec1(l)[c]] for c in AX]
    return nullspace(rows, 32)


def check_projector(seed, SIG):
    rng = np.random.default_rng(seed)
    l, fb = SF.randpure(rng), SF.randpure(rng)
    Pm, al, be = projector(l, fb, SIG)
    idem = bool(np.all((Pm.dot(Pm) - Pm) % P == 0))
    rk = rank(Pm)
    T = tangent_basis(l)
    tang = all(np.all((Pm.dot(m(v)) - m(v)) % P == 0) for v in T)
    Q = (m(I32) - Pm) % P
    span = rank(np.concatenate([Q, np.stack([m(G[a].dot(fb)) for a in AX], axis=1)], axis=1)) == rank(np.stack([m(G[a].dot(fb)) for a in AX], axis=1))
    return dict(seed=seed, SIG=SIG, idempotent=idem, rank=rk, ntangent=len(T), identity_on_tangent=tang,
                image_of_1mP_in_span_gfb=bool(span), alpha_nonzero=al != 0, beta_nonzero=be != 0)


def translate(l, fb, eps, SIG):
    """(3.5): l' = mu - 1/2 Pperp(mu, fb) mu, mu = l + eps (Pperp from (3.4) evaluated at mu)."""
    mu = m(l + eps)
    Pm, al, be = projector(mu, fb, SIG)
    Pperp = (m(I32) - Pm) % P
    return (mu - inv(2) * Pperp.dot(mu)) % P


if __name__ == '__main__':
    t00 = time.time()
    out = dict(prime=P, projector=[], translation=[])
    for SIG in (1, -1):
        for seed in (11, 12):
            r = check_projector(seed, SIG)
            out['projector'].append(r)
            print(r, round(time.time() - t00, 1), flush=True)
    good = [r['SIG'] for r in out['projector'] if r['idempotent'] and r['identity_on_tangent']]
    SIGg = good[0] if good else 1
    for seed in (21, 22, 23):
        rng = np.random.default_rng(seed)
        l, fb, f = SF.randpure(rng), SF.randpure(rng), SF.randpure(rng)
        for e in (1, 3):
            lp = translate(l, fb, e * f % P, SIGg)
            pure = [int(x) for x in bil1(lp, lp)]
            out['translation'].append(dict(seed=seed, eps=e, SIG=SIGg, pure=all(x == 0 for x in pure)))
            print(out['translation'][-1], round(time.time() - t00, 1), flush=True)
    json.dump(out, open('C0013-ck37-transcription.json', 'w'), indent=1)
