"""C7.1(b) (track C): the r-sector of the regulated supertrace, exactly, by row replacement; checked against brute force.

Setting: theta (n, traced), r (k, Berezin-integrated, not traced), regulator exp(-r.T theta) at the end of the chain
(T: k x n).  Chain operators: Gaussian fields ('G', M), c-number linear operators ('L', alpha, beta) and r-linear
operators ('R', A, B) = sum_a r_a (A[a].theta + B[a].d).
    I = int d^k r  STr_theta( O_1 ... O_N exp(-r.T theta) ).
Reduction: expand each r-linear operator over a (r_a moved to the far left, with signs); the r-integral of
r_{a_1}...r_{a_m} exp(-r.Theta), Theta = T theta, is a signed product of the complementary Theta_b (rows placed at the
end of the chain); the remaining c-number chain is one bordered Pfaffian (C0007_wick).  Multilinearity in the rows
makes the a-sum equal to the multilinear coefficient of the Pfaffian with rows Theta_b + sum_p eps_p X_{p b}; here the
expanded sum is used (exact; cost k!/(k-m)! Pfaffians) and validated against brute force on Lambda(C^n) x Lambda(C^k).
"""
import itertools, json, sys
import numpy as np
import C0007_wick as W

P = W.P
inv = W.inv


def chain_with_rows(n, chain, extra_rows):
    """c-number chain (G, L) followed by extra theta-rows (multiplication operators, odd) at the end."""
    ch = list(chain) + [('L', list(r), [0] * n) for r in extra_rows]
    return W.stra(n, ch)


def rsector(n, k, T, chain):
    """exact I by expansion over the r-components of the r-linear operators."""
    rops = [i for i, o in enumerate(chain) if o[0] == 'R']
    m = len(rops)
    if m > k:
        return 0
    total = 0
    for assign in itertools.permutations(range(k), m):
        # build c-number chain; track sign of moving r's to the far left: r_a passes all odd operators before it
        ch = []
        sign = 1
        odd_before = 0
        rs = []
        ri = 0
        for o in chain:
            if o[0] == 'R':
                a = assign[ri]; ri += 1
                if odd_before % 2:
                    sign = -sign
                rs.append(a)
                ch.append(('L', list(o[1][a]), list(o[2][a])))
                odd_before += 1        # the linear operator is odd (the r was moved out, leaving L)
            elif o[0] == 'L':
                ch.append(o)
                odd_before += 1
            else:
                ch.append(o)
        # r_{rs[0]} ... r_{rs[m-1]} on the far left (in this order, each moved past the earlier moved r's too):
        # moving r_a past the previously extracted r's is already accounted for by keeping them in order.
        # Berezin: int d^k r  r_{rs} exp(-r.Theta) = sign_r * prod_{b not in rs} (-Theta_b) in increasing b
        comp = [b for b in range(k) if b not in rs]
        # sign of the permutation (rs + comp) -> sorted, and the exp expansion order
        perm = list(rs) + comp
        inv_count = sum(1 for i in range(k) for j in range(i + 1, k) if perm[i] > perm[j])
        s_r = -1 if inv_count % 2 else 1
        rows = [[(-int(T[b][i])) % P for i in range(n)] for b in comp]
        val = chain_with_rows(n, ch, rows)
        nrw = len(rows)
        s_rows = -1 if (nrw * (nrw + 1) // 2) % 2 else 1        # fitted against brute force (see __main__)
        total = (total + sign * s_r * s_rows * val) % P
    return total


# ---------------------------------------------------------------- brute force on Lambda(theta) (x) Lambda(r)
def brute(n, k, T, chain):
    N = n + k
    D = 1 << N
    gen_mul, gen_der = [], []
    for a in range(N):
        Mm = np.zeros((D, D), dtype=object); Dd = np.zeros((D, D), dtype=object)
        for x in range(D):
            s = bin(x & ((1 << a) - 1)).count('1')
            sg = -1 if s % 2 else 1
            if not (x >> a) & 1:
                Mm[x | (1 << a), x] = sg
            else:
                Dd[x ^ (1 << a), x] = sg
        gen_mul.append(Mm); gen_der.append(Dd)
    th = gen_mul[:n]; de = gen_der[:n]; rr = gen_mul[n:]
    I = np.eye(D, dtype=object)
    O = I.copy()
    for o in chain:
        if o[0] == 'G':
            M = o[1]
            E = I.copy()
            for i in range(n):
                for j in range(i + 1, n):
                    if M[i][j] % P:
                        E = E.dot(I + M[i][j] * th[i].dot(th[j]))
            O = O.dot(E) % P
        elif o[0] == 'L':
            O = O.dot(sum(int(o[1][a]) * th[a] + int(o[2][a]) * de[a] for a in range(n))) % P
        else:
            R = 0
            for a in range(k):
                R = R + rr[a].dot(sum(int(o[1][a][i]) * th[i] + int(o[2][a][i]) * de[i] for i in range(n)))
            O = O.dot(R) % P
    # regulator exp(-r.T theta) = prod_b (1 - r_b Theta_b)  (even factors commute)
    for b in range(k):
        Th = sum(int(T[b][i]) * th[i] for i in range(n))
        O = O.dot(I - rr[b].dot(Th)) % P
    # partial supertrace over theta with r^z read off on the right, then Berezin (top r-coefficient)
    full_r = ((1 << k) - 1) << n
    tot = 0
    for x in range(1 << n):
        col = O[:, x]
        tgt = x | full_r
        c = col[tgt]
        if c % P:
            # theta^x r^{full} as basis element is ordered theta first then r: matches mask ordering
            # r^z read on the right; r^z on the left differs by (-1)^{k|x|}
            tot = (tot + ((-1) ** (bin(x).count('1') * (1 + k))) * c) % P
    return int(tot % P)


def rand_rchain(n, k, rng, nG, nL, nR):
    kinds = ['G'] * nG + ['L'] * nL + ['R'] * nR
    rng.shuffle(kinds)
    out = []
    for kd in kinds:
        if kd == 'G':
            M = [[0] * n for _ in range(n)]
            for i in range(n):
                for j in range(i + 1, n):
                    v = int(rng.integers(0, P)); M[i][j] = v; M[j][i] = (-v) % P
            out.append(('G', M))
        elif kd == 'L':
            out.append(('L', [int(x) for x in rng.integers(0, P, n)], [int(x) for x in rng.integers(0, P, n)]))
        else:
            out.append(('R', [[int(x) for x in rng.integers(0, P, n)] for _ in range(k)],
                        [[int(x) for x in rng.integers(0, P, n)] for _ in range(k)]))
    return out


if __name__ == '__main__':
    rng = np.random.default_rng(5)
    res = []
    for n, k in ((2, 1), (2, 2), (3, 1), (3, 2), (3, 3), (4, 2), (4, 3), (4, 4), (5, 3)):
        for trial in range(8 if n < 5 else 3):
            T = [[int(x) for x in rng.integers(0, P, n)] for _ in range(k)]
            nR = int(rng.integers(0, k + 1))
            nL = int(rng.integers(0, 2 * n - nR + 2))
            ch = rand_rchain(n, k, rng, int(rng.integers(0, 3)), nL, nR)
            b = brute(n, k, T, ch)
            e = rsector(n, k, T, ch)
            ratio = (b * inv(e) % P) if e else None
            res.append(dict(n=n, k=k, nR=nR, nL=nL, brute=b, engine=e,
                            ratio=(1 if ratio == 1 else (-1 if ratio == P - 1 else ratio))))
    bad = [r for r in res if not ((r['brute'] == 0 and r['engine'] == 0) or r['ratio'] == 1)]
    nz = sum(1 for r in res if r['brute'])
    print('cases', len(res), 'nonzero', nz, 'bad', len(bad))
    for r in bad[:12]:
        print(r)
    json.dump(dict(prime=P, cases=res, bad=len(bad), nonzero=nz), open('C0007-rsector%s.json' % ('' if P == 1048573 else '-p%d' % P), 'w'), indent=1)
