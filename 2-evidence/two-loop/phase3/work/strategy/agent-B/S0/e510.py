#!/usr/bin/env python3
"""The Lie superalgebra E(5,10) on Fourier modes, written from its definition.

Strategy agent B, I8 project, stage S0 (dictionary test).

Even part: divergence-free vector fields on C^5.  Odd part: closed two-forms.
On Fourier modes exp(k.y):

    vector field  X = x exp(k.y),   x in C^5,  x.k = 0;
    two-form      W = w exp(k.y),   w antisymmetric 5x5,  k ^ w = 0
                  (for instance w = k ^ a, the differential of a exp(k.y)).

Brackets, with two constants g and u (both 1 in the standard normalization):

    [X, Y]  = g ((x.l) y - (y.k) x)                 at k + l   (Lie bracket)
    [X, W]  = g L_X W = g ((x.l) w + k ^ (i_x w))   at k + l   (Lie derivative)
    [W, X]  = -[X, W]
    [W, W'] = u Z,  Z the vector field with  i_Z vol = W ^ W'   at k + l.

This file does not import or copy any code of the release.  It is used by the
other S0 scripts to recompute quantities that the release stores.
"""
from itertools import permutations
import numpy as np

N = 5

def _eps():
    e = np.zeros((N,) * N, dtype=np.int64)
    for p in permutations(range(N)):
        s = 1
        for i in range(N):
            for j in range(i + 1, N):
                if p[i] > p[j]:
                    s = -s
        e[p] = s
    return e
EPS = _eps()

def vec(k, x):
    k = np.array(k, dtype=object); x = np.array(x, dtype=object)
    assert int(k @ x) == 0, "vector field is not divergence-free"
    return ("V", k, x)

def form_from_potential(k, a):
    """the closed two-form d(a exp(k.y)) = (k ^ a) exp(k.y)"""
    k = np.array(k, dtype=object); a = np.array(a, dtype=object)
    return ("F", k, np.outer(k, a) - np.outer(a, k))

def form(k, w):
    k = np.array(k, dtype=object); w = np.array(w, dtype=object)
    assert (w + w.T == 0).all()
    # closedness: k_[i w_jk] = 0
    c = np.einsum("i,jk->ijk", k, w)
    c = c + c.transpose(1, 2, 0) + c.transpose(2, 0, 1)
    assert not c.any(), "two-form is not closed"
    return ("F", k, w)

def bracket(A, B, g=1, u=1):
    ta, k, a = A; tb, l, b = B
    if ta == "V" and tb == "V":
        return ("V", k + l, g * ((a @ l) * b - (b @ k) * a))
    if ta == "V" and tb == "F":
        ix = a @ b                                   # (i_x w)_j = x^m w_mj
        return ("F", k + l, g * ((a @ l) * b + np.outer(k, ix) - np.outer(ix, k)))
    if ta == "F" and tb == "V":
        t, m, c = bracket(B, A, g, u)
        return (t, m, -c)
    # i_Z vol = W ^ W'  <=>  Z^m = (1/4) eps^{m i j k l} w_ij w'_kl
    z4 = np.einsum("mijkl,ij,kl->m", EPS.astype(object), a, b)
    assert all(int(v) % 4 == 0 for v in z4)
    return ("V", k + l, u * np.array([int(v) // 4 for v in z4], dtype=object))

def pairing(X, W_potential):
    """<X, d alpha> = alpha(X): the invariant odd pairing, on opposite momenta."""
    return int(X[2] @ np.array(W_potential, dtype=object))

if __name__ == "__main__":
    # self-test: graded Jacobi identity on random integer modes, for random g, u
    rng = np.random.default_rng(20261121)
    def rvec():
        k = rng.integers(-5, 6, N)
        while not k.any(): k = rng.integers(-5, 6, N)
        j = int(np.nonzero(k)[0][0])
        # project a random y to the divergence-free part: x = y k_j - (y.k) e_j
        y = rng.integers(-5, 6, N); x = y * k[j]; x[j] -= k @ y
        return vec(k, x)
    def rform():
        return form_from_potential(rng.integers(-5, 6, N), rng.integers(-5, 6, N))
    par = lambda s: 0 if s[0] == "V" else 1
    def add(P, Q, sP=1, sQ=1):
        assert P[0] == Q[0] and (P[1] == Q[1]).all()
        return (P[0], P[1], sP * P[2] + sQ * Q[2])
    count = 0
    for trial in range(400):
        g, u = int(rng.integers(1, 6)), int(rng.integers(1, 6))
        A, B, C = [rvec() if rng.integers(0, 2) else rform() for _ in range(3)]
        br = lambda P, Q: bracket(P, Q, g, u)
        # [A,[B,C]] = [[A,B],C] + (-1)^{|A||B|} [B,[A,C]]
        lhs = br(A, br(B, C))
        rhs = add(br(br(A, B), C), br(B, br(A, C)), 1, (-1) ** (par(A) * par(B)))
        assert lhs[0] == rhs[0] and (lhs[2] == rhs[2]).all(), (trial, A[0], B[0], C[0])
        # graded antisymmetry
        s = br(A, B); t = br(B, A)
        assert (s[2] == -(-1) ** (par(A) * par(B)) * t[2]).all()
        # outputs stay divergence-free / closed
        if s[0] == "V": vec(s[1], s[2])
        else: form(s[1], s[2])
        count += 1
    print("graded Jacobi identity, antisymmetry and closure: %d random triples with random g, u: all pass" % count)
