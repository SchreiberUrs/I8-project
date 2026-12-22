"""C8.1(b) (track C): the stabilizer of A's fixture in so(11), exactly (rational ranks).

so(11) acts on spinors by Sigma_ab = 1/2 G_a G_b (a < b); A's fixture: Cartan point lambda_C = e0, normal direction
e7 (line lambda(t) = e0 + t e7), lbar = e31 + e24.  Reports dim stab(e0), stab of the line (e0 and e7 fixed),
stab(lbar), and of the full fixture (pointwise and with the line allowed to rescale t), plus the Levi type (the
Cartan stabilizer is the parabolic p_5 of B5, dim 40).
"""
import itertools, json
import numpy as np
from fractions import Fraction
import C0002_kernels as K0
from flint import fmpq_mat

G = [g.astype(np.int64) for g in K0.G]
gens = [(a, b) for a in range(11) for b in range(a + 1, 11)]
SIG = [G[a].dot(G[b]) for a, b in gens]          # 55 generators (factor 1/2 irrelevant for kernels)


def unit(i):
    e = np.zeros(32, dtype=np.int64); e[i] = 1
    return e


def kernel_dim(cols):
    """dim of {c in Q^55 : sum_i c_i col_i = 0} for columns col_i in Q^m."""
    M = np.stack(cols, axis=1)
    A = fmpq_mat(M.shape[0], M.shape[1], [int(x) for x in M.flatten()])
    return M.shape[1] - A.rank()


def stab_cols(vecs, rescale=None):
    """columns of the linear map so(11) -> (C^32)^len(vecs), X -> (X v_1, ..., X v_k), optionally modulo
    rescaling of given vectors (X v in span(v) allowed): add extra columns."""
    cols = []
    for S in SIG:
        cols.append(np.concatenate([S.dot(v) for v in vecs]))
    return cols


if __name__ == '__main__':
    e0, e7 = unit(0), unit(7)
    lb = unit(31) + unit(24)
    out = {}
    out['dim_so11'] = 55
    out['stab_e0'] = kernel_dim(stab_cols([e0]))
    out['stab_e0_e7'] = kernel_dim(stab_cols([e0, e7]))
    out['stab_lbar'] = kernel_dim(stab_cols([lb]))
    out['stab_fixture_pointwise'] = kernel_dim(stab_cols([e0, e7, lb]))
    # allow t-rescaling with e0 fixed: X e0 = 0, X e7 = c e7 (extra free parameter c), X lbar = 0
    cols = []
    for S in SIG:
        cols.append(np.concatenate([S.dot(e0), S.dot(e7), S.dot(lb)]))
    extra = np.concatenate([np.zeros(32, dtype=np.int64), -e7, np.zeros(32, dtype=np.int64)])
    M = np.stack(cols + [extra], axis=1)
    A = fmpq_mat(M.shape[0], M.shape[1], [int(x) for x in M.flatten()])
    out['stab_fixture_with_t_rescaling'] = M.shape[1] - A.rank()
    # rank of {Sigma lambda} at the Cartan point and at a generic line point (orbit dimensions)
    for name, lam in (('cartan_e0', e0), ('line_point_t=1', e0 + e7)):
        M = np.stack([S.dot(lam) for S in SIG], axis=1)
        out['orbit_dim_' + name] = fmpq_mat(32, 55, [int(x) for x in M.flatten()]).rank()
    print(json.dumps(out, indent=1))
    json.dump(out, open('C0008-stabilizer.json', 'w'), indent=1)


def stabilizer_with_momenta():
    """dim of {X in stab(fixture) : X k_j = 0 for the five cut momenta (A's line momenta)} and for the four external
    momenta alone (vector action c_ab: (X k)_a = sum_b c_ab eta_bb k_b, c antisymmetric)."""
    import physical_gravitino_cut as fx
    p, kl = fx.momenta(fx.vector({2: 3, 7: 5}))
    SIGM = fx.SIG if hasattr(fx, 'SIG') else None
    eta = [int(np.diag(G[a].dot(G[a]))[0]) for a in range(11)]
    # momenta from fx are in fx.AXES order; map to our gamma index order
    axes = list(fx.AXES)
    e0, e7 = unit(0), unit(7)
    lb = unit(31) + unit(24)
    res = {}
    for name, vecs in (('externals', p), ('externals+loop', list(p) + list(kl))):
        rows_spin = []
        cols = []
        for (a, b), S in zip(gens, SIG):
            col = list(np.concatenate([S.dot(e0), S.dot(e7), S.dot(lb)]))
            # vector action of the plane (a,b): delta k_a = eta_bb k_b, delta k_b = -eta_aa k_a
            for k in vecs:
                kk = [0] * 11
                for i, ax in enumerate(axes):
                    kk[ax] = k[i]
                dv = [0] * 11
                dv[a] = eta[b] * kk[b]
                dv[b] = -eta[a] * kk[a]
                col += dv
            cols.append(np.array(col, dtype=np.int64))
        M = np.stack(cols, axis=1)
        A = fmpq_mat(M.shape[0], M.shape[1], [int(x) for x in M.flatten()])
        res['stab_fixture_and_' + name] = 55 - A.rank()
    return res


if __name__ == '__main__':
    r = stabilizer_with_momenta()
    print(r)
    d = json.load(open('C0008-stabilizer.json')); d.update(r)
    json.dump(d, open('C0008-stabilizer.json', 'w'), indent=1)
