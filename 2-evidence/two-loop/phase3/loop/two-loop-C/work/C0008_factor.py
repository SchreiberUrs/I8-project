"""C8.2(a) (track C): factorization of saturated chains, and the epsilon-saturated r-sector, checked by brute force.

(1) A chain of Gaussian fields (with at most one linear prefactor each) and exactly n linear operators D_p (D-rows),
    whose pi-parts are independent, has
        STr = s(n, f) (-1)^{inv} det[beta_1 ... beta_n] * Iθ,   Iθ = int d^n theta prod_fields (chain order),
    inv = number of (D-row, later field-prefactor-row) pairs, f = number of prefactor rows.  s(n, f) is fitted here.
(2) epsilon-saturated r-sector: r-linear operators R_p = sum_a r_a D_{w_{p,a}} plus extra insertions r_b (b in B) at
    the closing point, with |B| + #R = k: the regulator contributes 1, and
        I = sum_{sigma: R -> A bijective} sgn(sigma) * s_r(...) * STr(chain with R_p -> D_{w_{p,sigma(p)}}),
    with the sign of moving r's out (odd operators before p) and a fitted global convention sign.
Both are checked against brute force (C0008_susyward.chain_value) on random data.
"""
import itertools, json, sys
import numpy as np
import C0007_wick as W
import C0008_susyward as SW

P = W.P
assert P == SW.P
inv = W.inv


def berezin_fields(n, fields):
    """int d^n theta of the product of fields given as dense vectors (mask basis), chain order."""
    g = W  # use dense product via brute matrices
    th, de = W.brute_ops(n)
    th = [t.astype(object) for t in th]
    D = 1 << n
    vec = np.zeros(D, dtype=object); vec[0] = 1
    for f in reversed(fields):
        # multiply on the left: f * vec ; build f as operator
        M = np.zeros((D, D), dtype=object)
        for x in range(D):
            if f[x] % P:
                Op = np.eye(D, dtype=object)
                for a in range(n):
                    if (x >> a) & 1:
                        Op = Op.dot(th[a])
                M = M + int(f[x]) * Op
        vec = M.dot(vec) % P
    return int(vec[D - 1] % P)


def factor_test(rng, n, nf):
    """random chain: nf fields (dense random parity-homogeneous) and n D-rows; returns brute STr and factorized parts."""
    S = SW.setup(n, 0)
    K = np.zeros((n, n), dtype=np.int64)               # momenta irrelevant for the factorization (theta parts drop)
    items = []
    for _ in range(nf):
        par = int(rng.integers(0, 2))
        items.append(('F', SW.rand_field(n, rng, par), K, par))
    for _ in range(n):
        items.append(('D', [int(x) for x in rng.integers(0, P, n)]))
    rng.shuffle(items)
    # brute STr without regulator: k = 0
    O = S['I'].copy()
    for it in items:
        if it[0] == 'F':
            O = SW.mm(O, SW.field_matrix(S, it[1]))
        else:
            # D with a random theta part too (should drop out)
            a = [int(x) for x in rng.integers(0, P, n)]
            O = SW.mm(O, SW.lin(S, a, it[1]))
    par = np.array([(-1) ** bin(x).count('1') for x in range(S['D'])], dtype=np.int64)
    brute = int(np.sum(par * np.diag(O)) % P)
    betas = [it[1] for it in items if it[0] == 'D']
    from flint import nmod_mat
    det = int(nmod_mat([[int(b[i]) for b in betas] for i in range(n)], P).det())
    fields = [it[1] for it in items if it[0] == 'F']
    Ith = berezin_fields(n, fields)
    # inversions: D before an odd field
    invs = 0
    for i, it in enumerate(items):
        if it[0] == 'D':
            invs += sum(1 for it2 in items[i + 1:] if it2[0] == 'F' and it2[3] == 1)
    f_odd = sum(1 for it in items if it[0] == 'F' and it[3] == 1)
    return brute, det, Ith, invs, f_odd


if __name__ == '__main__':
    rng = np.random.default_rng(4)
    table = {}
    res = []
    for n in (2, 3, 4, 5, 6):
        for trial in range(14 if n < 6 else 6):
            nf = int(rng.integers(1, 4))
            b, d, I, invs, fo = factor_test(rng, n, nf)
            base = d * I % P * (-1 if invs % 2 else 1) % P
            if b == 0 and base == 0:
                res.append((n, fo, 'both0')); continue
            if b == 0 or base == 0:
                res.append((n, fo, 'MISMATCH', b, base)); continue
            r = b * inv(base) % P
            r = 1 if r == 1 else (-1 if r == P - 1 else r)
            res.append((n, fo, r))
    fit = {}
    ok = True
    for r in res:
        if r[2] in (1, -1):
            pred = -1 if (r[0] * (r[0] + 1) // 2) % 2 else 1
            ok &= (r[2] == pred)
    print('factorization sign (-1)^{n(n+1)/2} consistent:', ok, ' nonzero cases', sum(1 for r in res if r[2] in (1, -1)),
          ' mismatches', sum(1 for r in res if r[2] == 'MISMATCH'), [r for r in res if r[2] in (1,-1) and r[0] >= 5])


# ---------------------------------------------------------------- (2) epsilon-saturated r-sector
def eps_saturated_engine(n, k, items, Kphi, B):
    """items as in C0008_susyward (fields 'F' (vec, K, parity), 'D' v, 'R' W[a] (r-linear D)); extra r_b, b in B
    (in this order) at the closing point; regulator contributes 1 (saturated).  Exact sum over assignments, each
    c-number chain evaluated by brute STr on Lambda(C^n) (no r) -- tests only the sign bookkeeping."""
    S0 = SW.setup(n, 0)
    A = [a for a in range(k) if a not in B]
    rpos = [i for i, it in enumerate(items) if it[0] == 'R']
    m = len(rpos)
    assert m + len(B) == k
    # momentum to the right of each position
    Kright = []
    acc = np.array(Kphi, dtype=object)
    for it in reversed(items):
        Kright.append(acc.copy())
        if it[0] == 'F':
            acc = acc + np.array(it[2], dtype=object)
    Kright = Kright[::-1]
    total = 0
    for sigma in itertools.permutations(A, m):
        O = S0['I'].copy()
        odd = 0
        sign = 1
        par_chain = 0
        ri = 0
        for it, K in zip(items, Kright):
            if it[0] == 'F':
                O = SW.mm(O, SW.field_matrix(S0, it[1])); odd += it[3]; par_chain += it[3]
            elif it[0] == 'D':
                O = SW.mm(O, SW.Dop(S0, it[1], K)); odd += 1; par_chain += 1
            else:
                a = sigma[ri]; ri += 1
                if odd % 2:
                    sign = -sign
                O = SW.mm(O, SW.Dop(S0, it[1][a], K)); odd += 1; par_chain += 1
        if (len(B) * par_chain) % 2:
            sign = -sign
        perm = list(sigma) + list(B)
        invc = sum(1 for i in range(k) for j in range(i + 1, k) if perm[i] > perm[j])
        if invc % 2:
            sign = -sign
        par = np.array([(-1) ** bin(x).count('1') for x in range(S0['D'])], dtype=np.int64)
        total = (total + sign * int(np.sum(par * np.diag(O)) % P)) % P
    return total


def eps_test(rng, n, k, nl, nD, nR):
    S = SW.setup(n, k)
    Ks = [SW.rand_sym(n, rng) for _ in range(nl - 1)]
    Ks.append((-sum(Ks)) % P)
    Kphi = SW.rand_sym(n, rng)
    T = [[int(x) for x in rng.integers(0, P, n)] for _ in range(k)]
    items = []
    for j in range(nl):
        par = int(rng.integers(0, 2))
        items.append(('F', SW.rand_field(n, rng, par), Ks[j], par))
    items += [('D', [int(x) for x in rng.integers(0, P, n)]) for _ in range(nD)]
    items += [('R', [[int(x) for x in rng.integers(0, P, n)] for _ in range(k)]) for _ in range(nR)]
    rng.shuffle(items)
    B = sorted(rng.choice(k, k - nR, replace=False).tolist())
    extra = []
    for b in B:
        e = [0] * k; e[b] = 1
        extra.append(e)
    brute = SW.chain_value(S, items, Kphi, T, extra=extra)
    eng = eps_saturated_engine(n, k, items, Kphi, B)
    return brute, eng


def run_eps(rng):
    out = []
    for (n, k, nl, nD, nR) in [(3, 2, 2, 3, 1), (3, 3, 2, 2, 1), (3, 3, 2, 2, 2), (4, 2, 2, 3, 1), (4, 3, 3, 2, 2),
                               (3, 3, 3, 1, 2), (4, 3, 2, 3, 1), (4, 4, 2, 2, 2)]:
        for trial in range(4):
            b, e = eps_test(rng, n, k, nl, nD, nR)
            if b == 0 and e == 0:
                out.append((n, k, nR, 'both0')); continue
            if b == 0 or e == 0:
                out.append((n, k, nR, 'MISMATCH', b, e)); continue
            r = b * inv(e) % P
            out.append((n, k, nR, 1 if r == 1 else (-1 if r == P - 1 else r)))
    return out


if __name__ == '__main__':
    er = run_eps(np.random.default_rng(6))
    print('eps-saturated r-sector: nonzero agreements', sum(1 for r in er if r[-1] == 1), 'bad',
          sum(1 for r in er if r[-1] not in (1, 'both0')), 'of', len(er))
    json.dump(dict(prime=P, factorization=[list(map(str, r)) for r in res], eps=[list(map(str, r)) for r in er]),
              open('C0008-factor%s.json' % ('' if P == 1048573 else '-p%d' % P), 'w'), indent=1)
