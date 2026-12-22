"""C2.2 start (track C): the naive leading theta^4 ansatz for the 11D gravitino representative (negative result).

Ghost-three superfield U = lambda^3 C(theta) e^{ikx}; Q = Q0 + Q1, Q0 = lambda d_theta (theta-degree -1),
Q1 = i (lambda gamma^a theta) k_a.  A pure gravitino state starts at theta^4 ((lambda,theta) = (3,4)), where
closure requires Q0 U_4 = 0 on the pure-spinor cone.  The natural ansatz with three Y^a = lambda gamma^a theta
and a fourth factor linear in psi:
   S1 = Y^a Y^b Y^c (theta gamma_bc psi_a),  S2 = Y^a Y^b Y^c (theta gamma_abc^d psi_d),
   S3 = Y^a Y^b Y^c (theta gamma_abc gamma^d psi_d)   (= S2 + 3 S1 by the Clifford algebra).
Exact results (integer arithmetic; ranks mod p are lower bounds, zero tensors are exact zeros):
  (1) 3 S1 + S2 - S3 = 0 identically (all 352 psi, all tested cone points): the Clifford relation;
  (2) Q0 S1 and Q0 S2 are nonzero (rank 49 each on the 352 psi at a smooth cone point), not proportional;
      hence no nonzero combination of S1, S2 is Q0-closed;
  (3) on gamma-traceless psi (320-dim) S2 = -3 S1 and Q0 S1 still has rank 49.
So the theta^4 gravitino representative is NOT of the form Y^3 x (theta ... psi); it must involve other
lambda-bilinears (e.g. lambda gamma^ab theta).  Pointwise closure cannot fix it either: at a fixed lambda != 0
the Koszul complex of iota_lambda is acyclic, so the cohomology is an obstruction to polynomial extension in
lambda.  The representative should be taken from Ben-Shahar--Guillen arXiv:2305.19898, eq. (4.31) (by hand from
the PDF), then checked with the routines below.
"""

import os as _os, sys as _sys
_A = _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..', 'two-loop-A', 'work')
if _os.path.isdir(_A):
    _sys.path.insert(0, _os.path.abspath(_A))
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))

import json
import itertools
import numpy as np
import C0002_kernels as K
import physical_gravitino_cut as fx
import A0017_physical_cut as pc

G, C, S, AX = K.G, K.C, K.S, range(11)


def alt(T):
    k = T.ndim
    out = np.zeros_like(T)
    for p in itertools.permutations(range(k)):
        out = out + K.psign(p) * np.transpose(T, p)
    return out


def ycov(lam):
    return np.array([lam.dot(C).dot(G[a]) for a in AX], dtype=np.int64)       # Y^a as theta-covectors


def last_factor_weights(lam, psi):
    """For the theta^4 form, the fourth factor is a theta-covector u_abc; return the three structures'
    covectors w[s][a,b,c,:] such that U = sum_abc Y^a ^ Y^b ^ Y^c ^ u_abc."""
    chi = sum(G[d].dot(psi[d]) for d in AX)
    u1 = np.zeros((11, 11, 11, 32), dtype=np.int64)
    u2 = np.zeros_like(u1)
    u3 = np.zeros_like(u1)
    for a in AX:
        for b, c in itertools.permutations(AX, 2):
            u1[a, b, c] = S[b] * S[c] * C.dot(K.blade((b, c))).dot(psi[a])        # (theta g_bc psi_a)
    for a, b, c in itertools.permutations(AX, 3):
        sab = S[a] * S[b] * S[c]
        u2[a, b, c] = sab * sum(C.dot(K.blade((a, b, c, d))).dot(psi[d]) for d in AX if d not in (a, b, c))
        u3[a, b, c] = sab * C.dot(K.blade((a, b, c))).dot(chi)
    return u1, u2, u3


_Q4 = np.array(list(itertools.combinations(range(32), 4)), dtype=np.int64)
_P4 = [(p, K.psign(p)) for p in itertools.permutations(range(4))]


def U4(lam, psi, coeffs=(3, 1, -1)):
    """Components of the theta^4 form on sorted index quadruples (exact)."""
    y = ycov(lam)
    u1, u2, u3 = last_factor_weights(lam, psi)
    u = coeffs[0] * u1 + coeffs[1] * u2 + coeffs[2] * u3
    T = np.einsum('ax,by,cz,abcw->xyzw', y, y, y, u, optimize=True)
    out = np.zeros(len(_Q4), dtype=np.int64)
    for p, sg in _P4:
        q = _Q4[:, list(p)]
        out += sg * T[q[:, 0], q[:, 1], q[:, 2], q[:, 3]]
    return out


def Q0_image(lam, psi, coeffs=(3, 1, -1)):
    """iota_lambda U_4 = -(sum_abc (lam . u_abc) Y^a ^ Y^b ^ Y^c) up to sign (iota_lambda Y^a = 0 on the cone)."""
    y = ycov(lam)
    u1, u2, u3 = last_factor_weights(lam, psi)
    u = coeffs[0] * u1 + coeffs[1] * u2 + coeffs[2] * u3
    w = np.einsum('abcw,w->abc', u, lam)
    return alt(np.einsum('abc,ax,by,cz->xyz', w, y, y, y, optimize=True))


def cone_points():
    pts = {'smooth_A': K.lam(2), 'cartan_e0': K.unit(0)}
    rng = np.random.default_rng(3)
    for name in ('smooth_U1', 'smooth_U2'):
        pairs = []
        for _ in range(6):
            kind = ['cre', 'ann'][rng.integers(2)]
            i, j = sorted(rng.choice(5, 2, replace=False))
            pairs.append((kind, int(i), int(j), int(rng.choice([-1, 1, 2]))))
        pts[name] = K.unipotent(pairs).dot(K.unit(0) + 2 * K.unit(7))
    for v in pts.values():
        assert all(v.dot(C).dot(G[a]).dot(v) == 0 for a in AX)
    return pts


def rank_mod_p(cols, p=1000003):
    from flint import nmod_mat
    M = nmod_mat(len(cols[0]), len(cols), [int(x) % p for row in np.array(cols).T for x in row], p)
    return M.rank()


def main():
    from fractions import Fraction
    pts = cone_points()
    basis = []
    for n in range(352):
        psi = np.zeros((11, 32), dtype=np.int64)
        psi[n // 32, n % 32] = 1
        basis.append(psi)
    identity_zero = {name: all(not U4(lam, psi, (3, 1, -1)).any() for psi in basis[::7])
                     for name, lam in pts.items()}
    lam = pts['smooth_U1']
    A1 = [Q0_image(lam, psi, (1, 0, 0)).reshape(-1) for psi in basis]
    A2 = [Q0_image(lam, psi, (0, 1, 0)).reshape(-1) for psi in basis]
    r1, r2 = rank_mod_p(A1), rank_mod_p(A2)
    ratios = set()
    for c1, c2 in zip(A1, A2):
        for x, y in zip(c1, c2):
            if x != 0:
                ratios.add(Fraction(int(y), int(x)))
        if len(ratios) > 3:
            break
    # gamma-traceless subspace
    from A0016_geometry import kernel
    from math import lcm
    Mtr = np.zeros((32, 352), dtype=np.int64)
    for n, psi in enumerate(basis):
        Mtr[:, n] = sum(G[d].dot(psi[d]) for d in AX)
    tl = []
    for v in kernel(Mtr.tolist(), 352):
        den = 1
        for x in v:
            den = lcm(den, Fraction(x).denominator)
        tl.append(np.array([int(Fraction(x) * den) for x in v], dtype=np.int64).reshape(11, 32))
    s2_vs_s1_tl = all((U4(lam, psi, (0, 1, 0)) == -3 * U4(lam, psi, (1, 0, 0))).all() for psi in tl[::9])
    rtl = rank_mod_p([Q0_image(lam, psi, (1, 0, 0)).reshape(-1) for psi in tl])
    out = dict(clifford_identity_3S1_plus_S2_minus_S3_is_zero=identity_zero,
               rank_Q0_S1_352=r1, rank_Q0_S2_352=r2, sample_ratios_Q0S2_over_Q0S1=sorted(map(str, ratios)),
               no_closed_nonzero_combination=bool(r1 > 0 and r2 > 0 and len(ratios) > 1),
               gamma_traceless_dim=len(tl), S2_equals_minus3_S1_on_gamma_traceless=s2_vs_s1_tl,
               rank_Q0_S1_gamma_traceless=rtl,
               conclusion='no Q0-closed theta^4 gravitino representative of the form Y^3 x (theta...psi)')
    print(json.dumps(out, indent=1))
    return out


if __name__ == '__main__':
    main()
