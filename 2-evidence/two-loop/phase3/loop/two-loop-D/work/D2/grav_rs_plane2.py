"""
Track D, INSTR-D-0002, D2.1 test 1b/1c (exact; companion of grav_rs_loop.py, which it imports textually).
 1b: same gravitino-loop graviton self-energy, plane H = span(e1, e2) (dim 2, N = 9), k = e1 + e2 (k^2 = 2):
     plane moments: H-directions exact (l^2/D, 3 l^4/(D(D+2)), cross 1/(D(D+2))), W-directions O(9) with r = 9 - 2 eps.
 1c: mutation control (sensitivity): spin-connection sign flipped (w -> -w) in the vertex, plane span(e1), gauge mode.
     A correct test must then fail already at eps -> 0 in both prescriptions.
Run: python3 grav_rs_plane2.py
"""
import numpy as np, sympy as sp, json, hashlib, sys
src = open('grav_rs_loop.py').read().split("if __name__ == '__main__':")[0]
exec(src)
WSIGN = 1
vsrc = src[src.index('def vertex('):src.index('def modmat(')]
vsrc = vsrc.replace("w = 0.5*(", "w = WSIGN*0.5*(")
exec(vsrc)          # redefine vertex with a sign switch on the spin connection
def setupK(H1, H2, K):
    Z = np.zeros(DIM, dtype=np.int64)
    V1_0 = vertex(Z, K, H1); V1_a = [vertex(e[a], K, H1) - V1_0 for a in range(DIM)]
    V2_0 = vertex(Z, -K, H2); V2_a = [vertex(e[a], -K, H2) - V2_0 for a in range(DIM)]
    Sa = [S9(e[a]) for a in range(DIM)]
    return V1_0, V1_a, V2_0, V2_a, Sa
def coeffs_modK(p, pre, K, Hset):
    ip = int(sp.sqrt_mod(-1, p))
    V1_0, V1_a, V2_0, V2_a, Sa = pre
    M = lambda X: modmat(X, p, ip)
    V10 = M(V1_0); V1 = [M(X) for X in V1_a]; V20 = M(V2_0); V2 = [M(X) for X in V2_a]; Sm = [M(X) for X in Sa]
    def lin(base, parts, vec):
        out = base.copy() if base is not None else np.zeros_like(parts[0])
        for a in range(DIM):
            if vec[a] % p: out = out + (vec[a] % p)*parts[a]
        return np.mod(out, p)
    Wset = [a for a in range(DIM) if a not in Hset]
    inv12 = pow(12, -1, p); i2 = pow(2, -1, p); i4 = pow(4, -1, p)
    table = []
    for x in [0, 1, 2, 3, 4]:
        cache = {}
        def f(l):
            key = tuple(int(v) for v in l)
            if key in cache: return cache[key]
            l = np.array(key, dtype=np.int64)
            q1 = l - x*K; q3 = l + (1 - x)*K
            val = tr4(lin(V10, V1, q1), lin(None, Sm, q1), lin(V20, V2, q3), lin(None, Sm, q3), p)
            cache[key] = val; return val
        f0 = f(np.zeros(DIM, dtype=np.int64))
        c = [0]*DIM; d = [0]*DIM
        for a in range(DIM):
            E1 = (f(e[a]) + f(-e[a]))*i2 % p; E2 = (f(2*e[a]) + f(-2*e[a]))*i2 % p
            d[a] = ((E2 - f0) - 4*(E1 - f0))*inv12 % p; c[a] = ((E1 - f0) - d[a]) % p
        def cab(a, b):
            P = (f(e[a]+e[b]) + f(-e[a]-e[b]) + f(e[a]-e[b]) + f(-e[a]+e[b]))*i4 % p
            return (P - f0 - c[a] - c[b] - d[a] - d[b]) % p
        cH = sum(c[a] for a in Hset) % p; cW = sum(c[a] for a in Wset) % p
        QHH = (3*sum(d[a] for a in Hset) + sum(cab(a, b) for a in Hset for b in Hset if a < b)) % p
        QHW = sum(cab(min(a, b), max(a, b)) for a in Hset for b in Wset) % p
        QWW = (3*sum(d[a] for a in Wset) + sum(cab(a, b) for a in Wset for b in Wset if a < b)) % p
        table.append([f0, cH, cW, QHH, QHW, QWW])
    return [0, 1, 2, 3, 4], table
def exact_tableK(H1, H2, K, Hset):
    pre = setupK(H1, H2, K)
    per = [coeffs_modK(p, pre, K, Hset) for p in PRIMES]
    xs = per[0][0]; m = len(PRIMES) - 1
    tab = [[crt_sym([per[j][1][ix][c] for j in range(len(PRIMES))], PRIMES) for c in range(6)] for ix in range(5)]
    tabm = [[crt_sym([per[j][1][ix][c] for j in range(m)], PRIMES[:m]) for c in range(6)] for ix in range(5)]
    assert tab == tabm, 'CRT not stable'
    return xs, tab
def assembleK(xs, tab, scheme, N, kappa):
    rr = N - 2*eps
    if scheme == 'plane':
        mo = [1, 1/Dd, rr/(N*Dd), 1/(Dd*(Dd+2)), rr/(N*Dd*(Dd+2)), rr*(rr+2)/(N*(N+2)*Dd*(Dd+2))]
    else:
        mo = [1, 1/Dd, 1/Dd, 1/(Dd*(Dd+2)), 1/(Dd*(Dd+2)), 1/(Dd*(Dd+2))]
    svals = [0, 1, 1, 2, 2, 2]
    cols = list(zip(*tab))
    total = 0
    for ci, col in enumerate(cols):
        s = svals[ci]
        poly = sp.Poly(sp.expand(sp.interpolate(list(zip(xs, col)), xsym)), xsym)
        Gs = sp.gamma(s + Dd/2)*sp.gamma(2 - s - Dd/2)/sp.gamma(Dd/2)
        for (n,), co in poly.terms():
            Bn = sp.beta(n + s + Dd/2 - 1, s + Dd/2 - 1)
            total += mo[ci]*co*kappa**s*sp.gammasimp(Gs*Bn/REF)
    return total
if __name__ == '__main__':
    rng = np.random.default_rng(4052)
    out = []
    K2 = e[0] + e[1]
    runs = []
    for i in range(2):
        zeta = rng.integers(-2, 3, DIM); H1 = np.outer(K2, zeta) + np.outer(zeta, K2)
        R = rng.integers(-2, 3, (DIM, DIM)); H2 = R + R.T
        runs.append(('1b-gauge-plane2', H1, H2, K2, [0, 1], 9, 1))
    R = rng.integers(-2, 3, (DIM, DIM)); H1 = R + R.T; R = rng.integers(-2, 3, (DIM, DIM)); H2 = R + R.T
    runs.append(('1b-control-nongauge-plane2', H1, H2, K2, [0, 1], 9, 1))
    zeta = rng.integers(-2, 3, DIM); H1 = np.outer(e[0], zeta) + np.outer(zeta, e[0])
    R = rng.integers(-2, 3, (DIM, DIM)); H2 = R + R.T
    runs.append(('1c-mutation-wsign-gauge-plane1', H1, H2, e[0], [0], 10, -1))
    for name, H1, H2, K, Hset, N, ws in runs:
        WSIGN = ws
        xs, tab = exact_tableK(H1, H2, K, Hset)
        kappa = int(K @ K)
        res = {s: str(assembleK(xs, tab, s, N, kappa)) for s in ('plane', 'ambient')}
        print(name, 'N =', N, 'k =', K.tolist(), '| done', flush=True)
        out.append((name, H1.tolist(), H2.tolist(), K.tolist(), Hset, N, ws, res['plane'], res['ambient']))
    canon = json.dumps(out)
    open('grav_rs_plane2.out', 'w').write(canon + '\n')
    print('result sha256:', hashlib.sha256(canon.encode()).hexdigest())
