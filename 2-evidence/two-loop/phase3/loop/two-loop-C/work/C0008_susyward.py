"""C8.1(a) (track C): the SUSY Ward identity of the regulated supertrace, checked exactly by brute force.

Model (any n, k): theta (n, traced), r (k, Berezin-integrated), regulator exp(-r.T theta) closing the chain.
Momenta are symmetric n x n matrices K_j with sum_j K_j = 0 (the legs) and K_phi for the loop field; an operator at
position p acts with the momentum of everything to its right.  Chain items: legs (multiplication by functions Psi_j),
D_v = v.d - 1/2 v^T K theta (odd), r-linear operators sum_a r_a D_{w_a} (even).  q_eps = eps.d + 1/2 eps^T K theta.
Identity (graded trace of [q, chain . reg]):
    sum_j (-1)^{|before j|} I(..., q^{(j)} Psi_j, ...)  =  c . I(chain with (eps . T^T r) at the closing point),
c = +-1 fixed here; iterated with two supercharges:  I(Q_{e1} Q_{e2} X) = c^2 s . I(chain with (e1.T^T r)(e2.T^T r)).
Also the selection rule: if the chain carries m r's, inserting k > K - m extra r's gives 0.
"""
import itertools, json, sys
import numpy as np

P = int(sys.argv[1]) if len(sys.argv) > 1 and sys.argv[1].isdigit() else 1048573


def setup(n, k):
    N = n + k
    D = 1 << N
    mul, der = [], []
    for a in range(N):
        Mm = np.zeros((D, D), dtype=np.int64); Dd = np.zeros((D, D), dtype=np.int64)
        for x in range(D):
            s = bin(x & ((1 << a) - 1)).count('1')
            sg = -1 if s % 2 else 1
            if not (x >> a) & 1:
                Mm[x | (1 << a), x] = sg
            else:
                Dd[x ^ (1 << a), x] = sg
        mul.append(Mm % P); der.append(Dd % P)
    return dict(n=n, k=k, D=D, th=mul[:n], de=der[:n], rr=mul[n:], I=np.eye(D, dtype=np.int64))


def mm(A, B):
    return (A.dot(B)) % P


def lin(S, a, b):
    """operator a.theta + b.d"""
    out = np.zeros((S['D'], S['D']), dtype=np.int64)
    for i in range(S['n']):
        if a[i] % P:
            out = (out + int(a[i]) * S['th'][i]) % P
        if b[i] % P:
            out = (out + int(b[i]) * S['de'][i]) % P
    return out


def Dop(S, v, K):
    a = (-(np.array(v, dtype=object).dot(np.array(K, dtype=object))) * pow(2, P - 2, P)) % P
    return lin(S, a, v)


def qop(S, e, K):
    a = ((np.array(e, dtype=object).dot(np.array(K, dtype=object))) * pow(2, P - 2, P)) % P
    return lin(S, a, e)


def field_matrix(S, vec):
    """multiplication operator by the theta-function with coefficient vector vec (mask basis over theta only)."""
    out = np.zeros((S['D'], S['D']), dtype=np.int64)
    for x in range(1 << S['n']):
        c = int(vec[x]) % P
        if not c:
            continue
        M = S['I'].copy()
        for a in range(S['n']):
            if (x >> a) & 1:
                M = mm(M, S['th'][a])
        out = (out + c * M) % P
    return out


def apply_to_function(S, Op, vec):
    """Op acting on the function vec (theta-only, as a vector in the big space with r = 0 component)."""
    big = np.zeros(S['D'], dtype=np.int64)
    big[:1 << S['n']] = vec
    res = Op.dot(big) % P
    return res[:1 << S['n']]


def regulated_strace(S, O, T):
    n, k = S['n'], S['k']
    for b in range(k):
        Th = sum(int(T[b][i]) * S['th'][i] for i in range(n)) % P
        O = mm(O, (S['I'] - mm(S['rr'][b], Th)) % P)
    full_r = ((1 << k) - 1) << n
    tot = 0
    for x in range(1 << n):
        c = O[x | full_r, x]
        if c % P:
            tot = (tot + ((-1) ** (bin(x).count('1') * (1 + k))) * int(c)) % P
    return tot


def chain_value(S, items, Kphi, T, extra=None):
    """items: list of ('F', vec, Kj, parity) / ('D', v) / ('R', W) ; computes momenta, builds operator, regulated STr.
    extra: list of r-coefficient vectors c (insert (c.r) at the closing point, before the regulator)."""
    n = S['n']
    # momentum to the right of each position
    Kright = []
    acc = np.array(Kphi, dtype=object)
    for it in reversed(items):
        Kright.append(acc.copy())
        if it[0] == 'F':
            acc = acc + np.array(it[2], dtype=object)
    Kright = Kright[::-1]
    O = S['I'].copy()
    for it, K in zip(items, Kright):
        if it[0] == 'F':
            O = mm(O, field_matrix(S, it[1]))
        elif it[0] == 'D':
            O = mm(O, Dop(S, it[1], K))
        else:
            R = np.zeros((S['D'], S['D']), dtype=np.int64)
            for a in range(S['k']):
                R = (R + mm(S['rr'][a], Dop(S, it[1][a], K))) % P
            O = mm(O, R)
    for c in (extra or []):
        O = mm(O, sum(int(c[a]) * S['rr'][a] for a in range(S['k'])) % P)
    return regulated_strace(S, O, T)


def rand_sym(n, rng):
    A = rng.integers(0, P, (n, n))
    return ((A + A.T) % P).astype(np.int64)


def rand_field(n, rng, parity):
    v = np.zeros(1 << n, dtype=np.int64)
    for x in range(1 << n):
        if bin(x).count('1') % 2 == parity:
            v[x] = int(rng.integers(0, P))
    return v


def test(n, k, rng, nlegs, nD, nR, iterate=1):
    S = setup(n, k)
    Ks = [rand_sym(n, rng) for _ in range(nlegs - 1)]
    Ks.append((-sum(Ks)) % P)
    Kphi = rand_sym(n, rng)
    T = [[int(x) for x in rng.integers(0, P, n)] for _ in range(k)]
    legs = [('F', rand_field(n, rng, int(rng.integers(0, 2))), Ks[j]) for j in range(nlegs)]
    for j, l in enumerate(legs):
        par = int(bin(int(np.nonzero(l[1])[0][0])).count('1') % 2) if np.any(l[1]) else 0
        legs[j] = ('F', l[1], l[2], par)
    ops = [('D', [int(x) for x in rng.integers(0, P, n)]) for _ in range(nD)] + \
          [('R', [[int(x) for x in rng.integers(0, P, n)] for _ in range(k)]) for _ in range(nR)]
    items = legs + ops
    rng.shuffle(items)
    eps = [[int(x) for x in rng.integers(0, P, n)] for _ in range(iterate)]

    def parity(it):
        return it[3] if it[0] == 'F' else (1 if it[0] == 'D' else 0)

    def vary(items_in, e):
        """sum_j (-1)^{|before j|} items with leg j replaced by q^{(j)}_e Psi_j  -> list of (sign, items)."""
        out = []
        for j, it in enumerate(items_in):
            if it[0] != 'F':
                continue
            before = sum(parity(x) for x in items_in[:j]) % 2
            S_ = S
            qv = apply_to_function(S_, qop(S_, e, it[2]), it[1])
            new = list(items_in)
            new[j] = ('F', qv, it[2], 1 - it[3])
            out.append((-1 if before else 1, new))
        return out
    # LHS: iterate the variation (apply e_last first, i.e. Q_{e1}...Q_{ek} X)
    terms = [(1, items)]
    for e in reversed(eps):
        nxt = []
        for s, its in terms:
            for s2, its2 in vary(its, e):
                nxt.append((s * s2, its2))
        terms = nxt
    lhs = sum(s * chain_value(S, its, Kphi, T) for s, its in terms) % P
    # RHS: extra r-insertions (e . T^T r) at the closing point (order e1 ... ek)
    Tm = np.array(T, dtype=object)
    extra = [[int(x) for x in (Tm.dot(np.array(e, dtype=object)) % P)] for e in eps]
    rhs = chain_value(S, items, Kphi, T, extra=extra)
    c = -1 if (k * len(eps)) % 2 else 1          # c = (-1)^{k * iterations}, fitted below (Berezin convention)
    return lhs, c * rhs % P


if __name__ == '__main__':
    rng = np.random.default_rng(17)
    out = []
    for (n, k, nl, nD, nR, it) in [(3, 2, 2, 2, 1, 1), (3, 2, 3, 3, 0, 1), (3, 3, 2, 3, 1, 1), (4, 2, 3, 3, 1, 1),
                                    (3, 2, 2, 3, 1, 2), (3, 3, 3, 2, 1, 2), (4, 2, 2, 4, 1, 2), (3, 3, 2, 3, 0, 3), (3, 3, 3, 4, 1, 2), (4, 3, 2, 4, 1, 2)]:
        for trial in range(5):
            lhs, rhs = test(n, k, rng, nl, nD, nR, it)
            if rhs == 0 and lhs == 0:
                rel = 'both0'
            elif rhs == 0 or lhs == 0:
                rel = 'MISMATCH'
            else:
                rr = lhs * pow(rhs, P - 2, P) % P
                rel = 1 if rr == 1 else (-1 if rr == P - 1 else rr)
            out.append(dict(n=n, k=k, legs=nl, nD=nD, nR=nR, iterate=it, lhs=lhs, rhs=rhs, ratio=rel))
            print(out[-1], flush=True)
    nz = sum(1 for o in out if o['ratio'] == 1)
    bad = sum(1 for o in out if o['ratio'] not in (1, 'both0'))
    print('nonzero agreements', nz, 'bad', bad, 'of', len(out))
    json.dump(dict(prime=P, cases=out, nonzero_agreements=nz, bad=bad), open('C0008-susyward%s.json' % ('' if P == 1048573 else '-p%d' % P), 'w'), indent=1)
