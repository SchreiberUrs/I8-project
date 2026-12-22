"""Shared helpers: Euclidean 11D Clifford algebra on C^32, charge conjugation,
pure spinors, the CK smoothing map as a projection, the tangent projector.

Conventions (sandbox, not C's basis):
  gam[a], a=0..10 : Hermitian 32x32, {gam[a],gam[b]} = 2 delta_ab
  C               : C gam[a] C^-1 = -gam[a]^T, C^T = -C, C unitary
  <u,v>           := u^T C v           (antisymmetric)
  V^a(u,v)        := u^T C gam[a] v    (symmetric);  pure: V^a(l,l)=0
  N_ab(u)         := u^T C gam[a]gam[b] u, a<b  (the two-form of u)
  conj. spinor    : chi = cc(f) := C^-1 conj(f)   (upper-index version of fbar)
                    so that <l,chi> = sum_alpha l^alpha conj(f^alpha) = (l fbar)
"""
import numpy as np

s0 = np.eye(2, dtype=complex)
sx = np.array([[0, 1], [1, 0]], dtype=complex)
sy = np.array([[0, -1j], [1j, 0]], dtype=complex)
sz = np.array([[1, 0], [0, -1]], dtype=complex)


def kron(*ms):
    out = np.eye(1, dtype=complex)
    for m in ms:
        out = np.kron(out, m)
    return out


def build():
    gam = []
    for k in range(5):
        pre = [sz] * k
        post = [s0] * (4 - k)
        gam.append(kron(*pre, sx, *post))
        gam.append(kron(*pre, sy, *post))
    g11 = kron(sz, sz, sz, sz, sz)
    gam.append(g11)
    # charge conjugation: solve C g + g^T C = 0 for all a
    rows = []
    I = np.eye(32)
    for g in gam:
        # vec(C g) = (g^T kron I) vec(C) ; vec(g^T C) = (I kron g^T) vec(C)   (column-major vec)
        rows.append(np.kron(g.T, I) + np.kron(I, g.T))
    M = sum(r.conj().T @ r for r in rows)          # 1024 x 1024, Hermitian
    w, v = np.linalg.eigh(M)
    assert w[0] < 1e-9 and w[1] > 1e-6, (w[:3],)
    Cm = v[:, 0].reshape(32, 32, order="F")
    # normalise: unitary, phase fixed by the largest entry
    Cm = Cm * np.sqrt(32) / np.linalg.norm(Cm)
    k = np.argmax(abs(Cm))
    Cm = Cm * abs(Cm.flat[k]) / Cm.flat[k]
    return gam, Cm


GAM, C = build()
CI = np.linalg.inv(C)
CG = [C @ g for g in GAM]                      # symmetric
PAIRS = [(a, b) for a in range(11) for b in range(a + 1, 11)]
CGG = {(a, b): C @ GAM[a] @ GAM[b] for (a, b) in PAIRS}


def br(u, v):
    return u @ C @ v


def vec(u, v=None):
    v = u if v is None else v
    return np.array([u @ CG[a] @ v for a in range(11)])


def two(u):
    """antisymmetric 11x11 matrix N_ab(u) = u C gam_a gam_b u (a != b)."""
    N = np.zeros((11, 11), dtype=complex)
    for (a, b) in PAIRS:
        x = u @ CGG[(a, b)] @ u
        N[a, b] = x
        N[b, a] = -x
    return N


def cc(f):
    return CI @ np.conj(f)


def eta(l, lb):
    """eta = N_ab(l) N_ab(lb) summed over a,b (both orders)."""
    return np.sum(two(l) * two(lb))


def Kmat(nu, chi):
    """K^b_a = nu^T C gam^b gam_a chi   (11x11)."""
    K = np.zeros((11, 11), dtype=complex)
    for b in range(11):
        left = nu @ CG[b]
        for a in range(11):
            K[b, a] = left @ GAM[a] @ chi
    return K


def Ngen(chi):
    """32x11 matrix whose columns are gam_a chi."""
    return np.stack([GAM[a] @ chi for a in range(11)], axis=1)


def proj(nu, chi, want_resid=False):
    """pi_chi(nu): the point of the pure-spinor cone in nu + span{gam_a chi}.
    Solves V(nu,nu) + 2 K(nu,chi) c = 0 in the least-squares sense."""
    K = Kmat(nu, chi)
    rhs = -0.5 * vec(nu)
    c, *_ = np.linalg.lstsq(K, rhs, rcond=1e-11)
    lam = nu + Ngen(chi) @ c
    if want_resid:
        return lam, np.linalg.norm(K @ c - rhs), c
    return lam


def tangent_projector(lam, chi):
    """P(lam,chi): projector onto T_lam = {v : lam C gam^a v = 0} along span{gam_a chi}.
    P = 1 - Ngen(chi) R Lmat, with R a pseudo-inverse of K(lam,chi) on the image."""
    L = np.stack([lam @ CG[a] for a in range(11)], axis=0)        # 11x32, rows lam C gam^a
    G = Ngen(chi)                                                  # 32x11
    K = L @ G                                                      # = Kmat(lam,chi)
    R = np.linalg.pinv(K, rcond=1e-11)
    return np.eye(32) - G @ R @ L


def tangent_basis(lam, tol=1e-9):
    L = np.stack([lam @ CG[a] for a in range(11)], axis=0)
    u, s, vh = np.linalg.svd(L)
    rank = int(np.sum(s > tol * s[0]))
    return vh[rank:].conj().T, rank          # columns span the kernel


def fock(k):
    e = np.zeros(32, dtype=complex)
    e[k] = 1.0
    return e


def random_pure(rng, seed_pure=None):
    """generic pure spinor: project a random vector along span{gam_a chi0}."""
    chi0 = SEED if seed_pure is None else seed_pure
    for _ in range(50):
        nu = rng.normal(size=32) + 1j * rng.normal(size=32)
        lam, res, _ = proj(nu, chi0, want_resid=True)
        if res < 1e-9 and np.linalg.norm(vec(lam)) < 1e-9 * (1 + np.linalg.norm(lam) ** 2):
            return lam
    raise RuntimeError("no pure spinor found")


def _seed():
    """an explicit pure, non-Cartan spinor of the form e0 + e_k (searched)."""
    e0 = fock(0)
    for k in range(1, 32):
        l = e0 + fock(k)
        if np.linalg.norm(vec(l)) < 1e-12 and np.linalg.norm(two(l)) > 1e-12:
            return l, k
    raise RuntimeError("no seed")


SEED, SEED_K = _seed()
