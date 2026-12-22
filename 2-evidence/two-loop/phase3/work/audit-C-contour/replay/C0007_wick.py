"""C7.1(a) (track C): exact supertraces of operator chains on the Grassmann algebra Lambda(C^n) by one bordered
Pfaffian (Gaussian fields + Wick contractions of linear operators), validated against brute force.

Operators: G = exp(1/2 theta.M.theta) (multiplication, even) and linear L = alpha.theta + beta.d (odd).
Chain O = O_1 ... O_N.  Moving every G to the left: L G = G (L + beta^T M theta), so each L picks up
alpha <- alpha + M^T beta for every G to its right.  The standard (theta left, d right) symbol of L'_1...L'_m is the
Wick sum over pairings with contraction c_pq = beta_p . alpha_q (p < q).  The supertrace of a standard-ordered
operator is a Berezin integral over (theta, pi); with the Gaussian this is one bordered Pfaffian
    STr(O) = kappa(n, m) Pf [[Mbig, R^T], [-R, C]],  Mbig = [[M, 0], [0, 0]] on (theta, pi),  R = rows (alpha', beta'),
    C_pq = c_pq (p < q),
with a sign kappa(n, m) fixed here against brute force (2^n x 2^n matrices) and then used for n = 32.
"""
import itertools, json, sys
import numpy as np

P = int(sys.argv[1]) if len(sys.argv) > 1 and sys.argv[1].isdigit() else 1048573
inv = lambda a: pow(int(a) % P, P - 2, P)


def pf(A):
    A = [[int(x) % P for x in row] for row in A]
    n = len(A)
    if n % 2:
        return 0
    res = 1
    for k in range(0, n, 2):
        piv = next((j for j in range(k + 1, n) if A[k][j]), None)
        if piv is None:
            return 0
        if piv != k + 1:
            A[k + 1], A[piv] = A[piv], A[k + 1]
            for row in A:
                row[k + 1], row[piv] = row[piv], row[k + 1]
            res = -res
        p = A[k][k + 1]
        res = res * p % P
        ip = inv(p)
        for i in range(k + 2, n):
            c = A[k][i] * ip % P
            if c:
                rk1 = A[k + 1]
                Ai = A[i]
                for j in range(n):
                    Ai[j] = (Ai[j] - c * rk1[j]) % P
                for j in range(n):
                    A[j][i] = (A[j][i] - c * A[j][k + 1]) % P
            d = A[k + 1][i] * inv(A[k + 1][k]) % P
            if d:
                rk = A[k]
                Ai = A[i]
                for j in range(n):
                    Ai[j] = (Ai[j] - d * rk[j]) % P
                for j in range(n):
                    A[j][i] = (A[j][i] - d * A[j][k]) % P
    return res % P


def chain_matrix(n, chain):
    """chain: list of ('G', M) / ('L', alpha, beta).  Returns (X, m) with X the antisymmetric bordered matrix."""
    Ms = [np.array(o[1], dtype=object) % P for o in chain if o[0] == 'G']
    Mtot = sum(Ms) % P if Ms else np.zeros((n, n), dtype=object)
    rows = []
    for i, o in enumerate(chain):
        if o[0] != 'L':
            continue
        a = np.array(o[1], dtype=object) % P
        b = np.array(o[2], dtype=object) % P
        for o2 in chain[i + 1:]:
            if o2[0] == 'G':
                a = (a + np.array(o2[1], dtype=object).T.dot(b)) % P
        rows.append((a, b))
    m = len(rows)
    N = 2 * n + m
    X = [[0] * N for _ in range(N)]
    for i in range(n):
        for j in range(n):
            X[i][j] = int(Mtot[i, j]) % P
    for p, (a, b) in enumerate(rows):
        for i in range(n):
            X[i][2 * n + p] = int(a[i]) % P
            X[2 * n + p][i] = (-int(a[i])) % P
            X[n + i][2 * n + p] = int(b[i]) % P
            X[2 * n + p][n + i] = (-int(b[i])) % P
    for p in range(m):
        for q in range(p + 1, m):
            c = int(sum(int(x) * int(y) for x, y in zip(rows[p][1], rows[q][0])) % P)
            X[2 * n + p][2 * n + q] = (CSIGN * c) % P
            X[2 * n + q][2 * n + p] = (-CSIGN * c) % P
    return X, m


def kappa(n, m):
    """sign (-1)^{d(d-1)/2}, d = m - n; fitted and checked against brute force (see __main__)."""
    d = m - n
    return -1 if (d * (d - 1) // 2) % 2 else 1


KAPPA = {}
CSIGN = -1


def stra(n, chain):
    X, m = chain_matrix(n, chain)
    return kappa(n, m) * pf(X) % P


# ---------------------------------------------------------------- brute force on Lambda(C^n)
def brute_ops(n):
    D = 1 << n
    th, de = [], []
    for a in range(n):
        T = np.zeros((D, D), dtype=object); Dd = np.zeros((D, D), dtype=object)
        for x in range(D):
            s = bin(x & ((1 << a) - 1)).count('1')
            sg = -1 if s % 2 else 1
            if not (x >> a) & 1:
                T[x | (1 << a), x] = sg
            else:
                Dd[x ^ (1 << a), x] = sg
        th.append(T); de.append(Dd)
    return th, de


def brute_chain(n, chain, th, de):
    D = 1 << n
    O = np.eye(D, dtype=object)
    for o in chain:
        if o[0] == 'G':
            M = o[1]
            E = np.eye(D, dtype=object)
            for i in range(n):
                for j in range(i + 1, n):
                    if M[i][j] % P:
                        E = E.dot(np.eye(D, dtype=object) + M[i][j] * th[i].dot(th[j]))
            O = O.dot(E) % P
        else:
            L = sum(int(o[1][a]) * th[a] + int(o[2][a]) * de[a] for a in range(n)) % P
            O = O.dot(L) % P
    par = np.array([(-1) ** bin(x).count('1') for x in range(D)], dtype=object)
    return int(sum(par[x] * O[x, x] for x in range(D)) % P)


def rand_chain(n, rng, nG, nL):
    ops = []
    kinds = ['G'] * nG + ['L'] * nL
    rng.shuffle(kinds)
    for k in kinds:
        if k == 'G':
            M = [[0] * n for _ in range(n)]
            for i in range(n):
                for j in range(i + 1, n):
                    v = int(rng.integers(0, P)); M[i][j] = v; M[j][i] = (-v) % P
            ops.append(('G', M))
        else:
            ops.append(('L', [int(x) for x in rng.integers(0, P, n)], [int(x) for x in rng.integers(0, P, n)]))
    return ops


def calibrate(rng):
    """determine kappa(n mod 4, m mod 4) and check consistency."""
    table, checks = {}, []
    for n in (2, 3, 4, 5):
        th, de = brute_ops(n)
        for nL in range(0, 2 * n + 1):
            for trial in range(3):
                ch = rand_chain(n, rng, int(rng.integers(0, 3)), nL)
                b = brute_chain(n, ch, th, de)
                X, m = chain_matrix(n, ch)
                f = pf(X)
                if f == 0 and b == 0:
                    checks.append((n, m, 'both0'))
                    continue
                if f == 0 or b == 0:
                    checks.append((n, m, 'MISMATCH', b, f))
                    continue
                s = b * inv(f) % P
                key = (n % 4, m % 4)
                sv = 1 if s == 1 else (-1 if s == P - 1 else s)
                if key in table and table[key] != sv:
                    checks.append((n, m, 'INCONSISTENT', table[key], sv))
                table.setdefault(key, sv)
                checks.append((n, m, 'ok', sv))
    return table, checks


if __name__ == '__main__':
    rng = np.random.default_rng(7)
    table, checks = calibrate(rng)
    bad = [c for c in checks if c[2] in ('MISMATCH', 'INCONSISTENT') or (c[2] == 'ok' and c[3] not in (1, -1))]
    formula_ok = all(kappa(n, n + 2 * j) == table[(n % 4, (n + 2 * j) % 4)] for n in range(2, 6) for j in range(-n // 2, n // 2 + 1)
                     if (n % 4, (n + 2 * j) % 4) in table)
    print('table', table)
    print('checks', len(checks), 'bad', bad[:10], 'kappa formula consistent with table', formula_ok)
    # final validation with the formula on fresh random chains
    rng = np.random.default_rng(11)
    ok = tot = 0
    for n in (2, 3, 4, 5):
        th, de = brute_ops(n)
        for trial in range(12):
            ch = rand_chain(n, rng, int(rng.integers(0, 4)), int(rng.integers(0, 2 * n + 2)))
            b = brute_chain(n, ch, th, de)
            tot += 1
            ok += (b == stra(n, ch))
    print('fresh validation', ok, '/', tot)
    json.dump(dict(prime=P, calibration=[list(map(str, c)) for c in checks], kappa_table={str(k): v for k, v in table.items()},
                   fresh_validation=[ok, tot]), open('C0007-wick%s.json' % ('' if P == 1048573 else '-p%d' % P), 'w'), indent=1)
