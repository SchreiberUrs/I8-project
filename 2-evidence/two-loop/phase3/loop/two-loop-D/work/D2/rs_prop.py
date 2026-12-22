"""Rarita-Schwinger kinetic operator with covariant Gamma.psi gauge fixing (coefficient -1/2) in strict 11D:
K^{mu rho}(p) = Gamma^{mu nu rho} p_nu - (1/2) Gamma^mu pslash Gamma^rho  (= -(1/2) Gamma^rho pslash Gamma^mu),
and its inverse S_{rho sigma}(p) fitted on a basis of covariant structures (exact rational coefficients)."""
import numpy as np, itertools
from fractions import Fraction
from cliff11 import G, D
I32 = np.eye(32, dtype=complex)
def slash(p): return sum(p[a]*G[a] for a in range(D))
def g3(m, n, r):
    # antisymmetrized product with unit weight
    tot = np.zeros((32, 32), dtype=complex)
    for perm, sgn in ((( m, n, r), 1), ((n, r, m), 1), ((r, m, n), 1), ((n, m, r), -1), ((m, r, n), -1), ((r, n, m), -1)):
        tot += sgn*G[perm[0]] @ G[perm[1]] @ G[perm[2]]
    return tot/6
def big(blockfun):
    M = np.zeros((32*D, 32*D), dtype=complex)
    for a in range(D):
        for b in range(D):
            M[32*a:32*a+32, 32*b:32*b+32] = blockfun(a, b)
    return M
def K(p):
    ps = slash(p)
    return big(lambda mu, rho: sum(g3(mu, nu, rho)*p[nu] for nu in range(D)) - 0.5*G[mu] @ ps @ G[rho])
def K_alt(p):
    ps = slash(p)
    return big(lambda mu, rho: -0.5*G[rho] @ ps @ G[mu])
rng = np.random.default_rng(1)
p = rng.integers(-3, 4, D).astype(float); p2 = p @ p
assert np.allclose(K(p), K_alt(p))
Sinv = np.linalg.inv(K(p))
ps = slash(p)
basis = {
  'G_s p G_r': big(lambda r, s: G[s] @ ps @ G[r]),
  'G_r p G_s': big(lambda r, s: G[r] @ ps @ G[s]),
  'pslash delta': big(lambda r, s: ps*(r == s)),
  'p_r G_s': big(lambda r, s: p[r]*G[s]),
  'G_r p_s': big(lambda r, s: G[r]*p[s]),
  'p_r p_s pslash/p2': big(lambda r, s: p[r]*p[s]*ps/p2),
}
A = np.array([v.flatten() for v in basis.values()]).T
coef, res, rank, sv = np.linalg.lstsq(A, (Sinv*p2).flatten(), rcond=None)
print({k: np.round(c, 10) for k, c in zip(basis, coef)}, 'residual', np.abs(A @ coef - (Sinv*p2).flatten()).max())
for names in (['G_s p G_r'], ['G_r p G_s'], ['G_s p G_r', 'pslash delta'], ['G_r p G_s', 'pslash delta'], ['G_s p G_r','G_r p G_s']):
    A = np.array([basis[n].flatten() for n in names]).T
    c, *_ = np.linalg.lstsq(A, (Sinv*p2).flatten(), rcond=None)
    print(names, np.round(c, 10), 'res', np.abs(A @ c - (Sinv*p2).flatten()).max())
names = ['G_r p G_s', 'pslash delta', 'p_r G_s', 'G_r p_s', 'p_r p_s pslash/p2']
A = np.array([basis[n].flatten() for n in names]).T
c, *_ = np.linalg.lstsq(A, (Sinv*p2).flatten(), rcond=None)
print('independent fit', names, [Fraction(x.real).limit_denominator(1000) for x in c], 'res', np.abs(A @ c - (Sinv*p2).flatten()).max())
for seed in (2, 3):
    rng2 = np.random.default_rng(seed); q = rng2.integers(-4, 5, D).astype(float); q2 = q @ q; qs = slash(q)
    Sq = big(lambda r, s: (Fraction(-2,9)*1.0)*G[r] @ qs @ G[s])
