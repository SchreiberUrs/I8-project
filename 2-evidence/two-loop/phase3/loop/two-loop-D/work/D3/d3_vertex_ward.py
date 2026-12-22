"""
Track D, INSTR-D-0003, D3.2 partial check (exact): the cubic gravitino-graviton vertex of grav_rs_loop.py satisfies the
pointwise linearized gauge identity  ({S2,S3} = 0 in the psi-psi-(diffeo ghost) sector of the strict 11D action):
   V(q, k, H_zeta) = K0(q+k) T(q) + Tbar(q) K0(q),   H_zeta = k (x) zeta + zeta (x) k,
with K0 the gauge-fixed RS kinetic operator (xi = -9/4) and T, Tbar the momentum-space versions of the
diffeomorphism + compensating local-Lorentz transformation of psi_mu and psibar_mu.  Ansatz (unknown rational coefficients):
   T    in span{ (zeta.q) 1, (zeta.k) 1, k_mu zeta_nu, zeta_mu k_nu, (k_a zeta_b - k_b zeta_a) Gamma^{ab} delta_mu nu },
   Tbar in the same span.  Coefficients are fitted (float least squares, then rationalized) on three stacked random configurations, then the identity is verified EXACTLY
(integer arithmetic) on fresh random configurations, with and without the spin-connection sign mutation.
Run: python3 -B d3_vertex_ward.py
"""
import numpy as np, sympy as sp, json, hashlib, itertools
from fractions import Fraction as Fr
src = open('grav_rs_loop.py').read().split("if __name__ == '__main__':")[0]
exec(src)
WSIGN = 1
vsrc = src[src.index('def vertex('):src.index('def modmat(')].replace("w = 0.5*(", "w = WSIGN*0.5*(")
exec(vsrc)
I32 = np.eye(32)
def basisT(q, kk, z):
    lam = sum((kk[a]*z[b] - kk[b]*z[a])*(GC[a] @ GC[b]) for a in range(DIM) for b in range(DIM) if a != b and (kk[a]*z[b] - kk[b]*z[a]) != 0)
    return [big(lambda m, n: (z @ q)*I32*(m == n)), big(lambda m, n: (z @ kk)*I32*(m == n)),
            big(lambda m, n: kk[m]*z[n]*I32), big(lambda m, n: z[m]*kk[n]*I32),
            big(lambda m, n: lam*(m == n))]
def system(q, kk, z):
    V = vertex(q, kk, np.outer(kk, z) + np.outer(z, kk))
    Kout = Kop(q + kk); Kin = Kop(q)
    B = basisT(q, kk, z)
    cols = [Kout @ b for b in B] + [b @ Kin for b in B]
    return V, cols
def fit(seeds):
    """least squares on several stacked random configurations (a single one leaves the ansatz degenerate)"""
    As, bs = [], []
    for seed in seeds:
        rng = np.random.default_rng(seed)
        q = rng.integers(-3, 4, DIM); kk = rng.integers(-2, 3, DIM); z = rng.integers(-2, 3, DIM)
        V, cols = system(q, kk, z)
        As.append(np.array([c.reshape(-1) for c in cols]).T); bs.append(V.reshape(-1))
    A = np.vstack(As); b = np.concatenate(bs)
    sol, res, rank, sv = np.linalg.lstsq(A, b, rcond=None)
    return [Fr(x.real).limit_denominator(64) for x in sol], float(np.abs(A @ sol - b).max()), int(rank)
def verify(coef, seed):
    rng = np.random.default_rng(seed)
    q = rng.integers(-3, 4, DIM); kk = rng.integers(-2, 3, DIM); z = rng.integers(-2, 3, DIM)
    V, cols = system(q, kk, z)
    den = 1
    for c in coef: den = sp.ilcm(den, c.denominator)
    lhs = den*V
    rhs = sum(int(c*den)*col for c, col in zip(coef, cols))
    R1, I1 = to_int(lhs); R2, I2 = to_int(rhs)          # exact integer matrices
    return bool(np.array_equal(R1, R2) and np.array_equal(I1, I2)), int(np.abs(R1 - R2).max() + np.abs(I1 - I2).max())
if __name__ == '__main__':
    out = {}
    coef, res, rank = fit((101, 102, 103))
    print('fitted coefficients (T: zq, zk, k_mu z_nu, z_mu k_nu, lam.Gamma | Tbar: same):', [str(c) for c in coef], 'float residual %.1e' % res, 'rank', rank)
    out['coefficients'] = [str(c) for c in coef]; out['fit_residual_below_1e-6'] = bool(res < 1e-6); out['fit_rank'] = rank   # floats kept out of the hash (BLAS-dependent digits)
    out['exact_checks'] = [verify(coef, s) for s in (202, 303, 404)]
    print('exact identity on fresh configurations:', out['exact_checks'])
    WSIGN = -1
    coefm, resm, rankm = fit((101, 102, 103))
    out['mutation_fit_residual_above_1'] = bool(resm > 1.0)
    out['mutation_exact_checks'] = [verify(coef, s) for s in (202, 303)]
    print('mutation (w -> -w): best-fit residual %.3e; identity with the unmutated coefficients:' % resm, out['mutation_exact_checks'])
    canon = json.dumps(out, sort_keys=True)
    open('d3_vertex_ward.out', 'w').write(canon + '\n')
    print('result sha256:', hashlib.sha256(canon.encode()).hexdigest())
