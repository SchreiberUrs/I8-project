"""Calibrate the cubic W^2 nabla f hook response per unit of c_*.

All table entries are coefficients of ordinary commuting spinor monomials.
The comparison divides the physical equation by i; only rational numbers
are needed. Inputs for W and nabla f are specified in the split diagonal
frame, outputs in the stated null coframe. This computes no value of c_*'s
coefficient in a unit-anomaly theory.
"""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations
import json
from pathlib import Path

import numpy as np
import actual_cubic_first_lift as old
from certify_spencer_geometry import membrane_polynomial
from spencer_general import VP

here = Path(__file__).resolve().parent
e = old.e


def sym_coefficients(mat):
    return {(i, j): int(mat[i, j]) + (int(mat[j, i]) if i != j else 0)
            for i in range(32) for j in range(i, 32)
            if int(mat[i, j]) + (int(mat[j, i]) if i != j else 0)}


def coframe():
    # theta = P eta E; the lowered gammas in the theta basis
    # satisfy 2 Gamma'_c = sum_a 2(eta P^-1)_{ac} Gamma_a.
    p = old.P
    pinv2 = p.T.copy()
    pinv2[10, 10] = 2
    assert np.array_equal(p @ pinv2, 2 * np.eye(11, dtype=int))
    change = np.diag(e.eta) @ pinv2
    down2 = np.einsum('ac,aij->cij', change, np.asarray(e.G))
    up = np.einsum('ca,aij->cij', p, np.asarray(e.G))
    v = [sym_coefficients(e.CC @ op) for op in up]
    assert all(v[j] == VP[j] for j in range(11))
    membrane = {}
    for a, b in combinations(range(11), 2):
        comm = down2[a] @ down2[b] - down2[b] @ down2[a]
        assert not np.any(comm % 2)
        membrane[a, b] = sym_coefficients(e.CC @ (comm // 2))
    flat = {(ab, s): x for ab, row in membrane.items() for s, x in row.items()}
    assert flat == membrane_polynomial()
    return v, membrane


def curvature_variation():
    W = sum((old.sample(83001 + j)[1] for j in range(6)),
            np.zeros((11,) * 4, dtype=np.int64))
    # 4 Q_W r_ij = sum_ab W_ijab Gamma^[a Gamma^b].
    gamma_up = [int(z)*g for z, g in zip(e.eta, e.G)]
    raw = np.zeros((11, 11, 32, 32), dtype=np.int64)
    for a in range(11):
        for b in range(11):
            if np.any(W[:, :, a, b]):
                raw += W[:, :, a, b, None, None] * (gamma_up[a] @ gamma_up[b])
    assert np.array_equal(raw, 2 * old.c.Wmat(W))


def main():
    v, four_mu = coframe()
    curvature_variation()
    torsion = json.loads((here/'actual_irreducible_torsion_83001.json').read_text())
    source = json.loads((here/'actual_bosonic_torsion_source_83001_mixed.json').read_text())
    # Q(E*b) = -E Qb; the old source records +Qb for b=-L Qc.
    # Physical tau is (-i/8)tau_*, M=(i/8)mu. The first lift
    # contributes 8i on the rho W Df part per unit coefficient of c_*.
    residual = defaultdict(Q)
    for a, spin, coeff in source['R14']:
        residual[a, tuple(spin)] -= 8 * Q(coeff)
    for hook in ['torsion429', 'torsion4290']:
        for a, spin, coeff in torsion[hook]:
            t = -256 * Q(coeff)
            for (u, w), row in four_mu.items():
                if a != u and a != w:
                    continue
                remaining, sign = (w, 1) if a == u else (u, -1)
                for s, numerator in row.items():
                    residual[remaining, tuple(sorted(tuple(spin) + s))] += sign*t*numerator/32
    for (a, b), spin, coeff in torsion['g22']:
        flux = 64 * Q(coeff)
        for removed, kept, sign in [(a,b,1),(b,a,-1)]:
            for s, x in v[removed].items():
                residual[kept, tuple(sorted(tuple(spin) + s))] -= sign*flux*x/8
    assert residual and not any(residual.values())
    def component(hook, leg, mon):
        return next(-256*Q(x) for a, s, x in torsion[hook] if a==leg and s==mon)
    print('4 mu = membrane_code on 55 two-blades; 11 translation quadrics agree')
    print('Full W curvature variation and physical flux identity verified',
          len(source['R14']), 'source coefficients,', len(residual), 'rows')
    print('Per unit c_*:', component('torsion429',1,[2,27]),
          component('torsion4290',0,[7,23]))


if __name__ == '__main__':
    main()
