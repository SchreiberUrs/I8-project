"""
Track D, INSTR-D-0002, D2.1 test 1 (exact, modular + CRT; eps-exact assembly).
Graviton self-energy from the strict 11D gravitino loop:
  L = e [ psibar_mu Gamma^{mu nu rho} D_nu psi_rho + xi psibar_mu Gamma^mu Gamma^nu D_nu (Gamma^rho psi_rho) ],
  xi = -9/4 (covariant Gamma.psi gauge fixing; propagator numerator S9 = G_r p G_s + 9 pslash delta - 2(p_r G_s + G_r p_s),
  S = S9/(9 p^2)), symmetric vielbein e = 1 + H/2, spin connection w_{nu ab} = (1/2)(k_b H_{nu a} - k_a H_{nu b}).
Euclidean, derivative -> momentum (common factor i dropped). Background diffeomorphism covariance of this
gauge-fixed sector implies k_alpha Sigma^{alpha beta, gamma delta}(k) = 0 for the loop alone (tadpoles scaleless).
Integration: Feynman parameter x, shift l = l' - x k (k = e_1, inside the plane H = span(e_1)); transverse tensor moments:
  'plane'  : parallel exact 1-dim, transverse O(10) angular with radial dimension r = 10 - 2 eps   (S3 / GR rule)
  'ambient': exact 11-dim isotropic angular, D-dim radial (strict tensor, analytic scalar)
Coefficient extraction by exact evaluation (mod primes p = 1 mod 4, BLAS in float64 with entries < 2^20), CRT to Z.
Run: python3 grav_rs_loop.py
"""
import numpy as np, sympy as sp, itertools, hashlib, json, sys
from cliff11 import G as Gc, D as DIM
PRIMES = [1048573, 1048549, 1048517, 1048433]  # p = 1 mod 4 (checked below)
for p in PRIMES: assert sp.isprime(p) and p % 4 == 1
XI_NUM, XI_DEN = -9, 4
SCALE_V = 32            # V is multiplied by 32 to clear denominators (xi/2*1/4*1/2)
def to_int(M):
    R = np.round(M.real).astype(np.int64); I = np.round(M.imag).astype(np.int64)
    assert np.allclose(M, R + 1j*I)
    return R, I
Gi = [to_int(g) for g in Gc]
def cmat(entries):  # helper: complex numpy from (R,I)
    return entries[0] + 1j*entries[1]
GC = [cmat(g) for g in Gi]
def g3(m, n, r):
    tot = np.zeros((32, 32), dtype=complex)
    for (a, b, c), sgn in (((m, n, r), 1), ((n, r, m), 1), ((r, m, n), 1), ((n, m, r), -1), ((m, r, n), -1), ((r, n, m), -1)):
        tot += sgn*GC[a] @ GC[b] @ GC[c]
    return tot/6
G3 = {(m, n, r): g3(m, n, r) for m in range(DIM) for n in range(DIM) for r in range(DIM)}
def slash(v): return sum(v[a]*GC[a] for a in range(DIM) if v[a] != 0) if any(v) else np.zeros((32, 32), complex)
def big(f):
    M = np.zeros((32*DIM, 32*DIM), dtype=complex)
    for a in range(DIM):
        for b in range(DIM):
            blk = f(a, b)
            if blk is not None: M[32*a:32*a+32, 32*b:32*b+32] = blk
    return M
def S9(p):
    ps = slash(p)
    return big(lambda r, s: GC[r] @ ps @ GC[s] + 9*ps*(r == s) - 2*(p[r]*GC[s] + GC[r]*p[s]))
def Kop(p, xi=XI_NUM/XI_DEN):
    ps = slash(p)
    return big(lambda mu, rho: sum(G3[(mu, nu, rho)]*p[nu] for nu in range(DIM)) + xi*GC[mu] @ ps @ GC[rho])
# propagator check (exact integers in float)
rng = np.random.default_rng(7)
pt = rng.integers(-3, 4, DIM); assert np.allclose(Kop(pt) @ S9(pt), 9*(pt @ pt)*np.eye(32*DIM)), 'propagator'
def vertex(q, k, H):
    """32*V for incoming psi momentum q, graviton momentum k, polarization H (symmetric 11x11)."""
    xi = XI_NUM/XI_DEN
    trH = np.trace(H)
    qs = slash(q); ks = slash(k)
    Hq = H @ q                               # (H q)_b = sum_nu H_{nu b} q_nu
    HG = [sum((H[m, a]*GC[a] for a in range(DIM) if H[m, a] != 0), np.zeros((32, 32), complex)) for m in range(DIM)]   # sum_a H_{m a} Gamma^a
    w = 0.5*(np.einsum('b,na->nab', k, H) - np.einsum('a,nb->nab', k, H))               # w[nu,a,b]
    Wsl = [0.25*sum(w[n, a, b]*GC[a] @ GC[b] for a in range(DIM) for b in range(DIM) if w[n, a, b] != 0) if np.any(w[n]) else np.zeros((32, 32), complex) for n in range(DIM)]
    HqG = slash(Hq)
    def blk(mu, rho):
        out = np.zeros((32, 32), complex)
        Gq = sum(G3[(mu, nu, rho)]*q[nu] for nu in range(DIM))
        out += 0.5*trH*Gq                                                                   # (a)
        out += -0.5*sum((H[mu, a]*sum(G3[(a, nu, rho)]*q[nu] for nu in range(DIM)) for a in range(DIM) if H[mu, a] != 0), np.zeros((32, 32), complex))   # (b1)
        out += -0.5*sum((G3[(mu, b, rho)]*Hq[b] for b in range(DIM) if Hq[b] != 0), np.zeros((32, 32), complex))           # (b2)
        out += -0.5*sum((H[rho, c]*sum(G3[(mu, nu, c)]*q[nu] for nu in range(DIM)) for c in range(DIM) if H[rho, c] != 0), np.zeros((32, 32), complex))  # (b3)
        out += sum(G3[(mu, nu, rho)] @ Wsl[nu] for nu in range(DIM))                        # (c)
        gf = 0.5*trH*GC[mu] @ qs @ GC[rho]                                                  # (d)
        gf += -0.5*HG[mu] @ qs @ GC[rho]                                                    # (e)
        gf += -0.5*GC[mu] @ HqG @ GC[rho]                                                   # (f)
        gf += -0.5*GC[mu] @ (qs + ks) @ HG[rho]                                             # (g)
        gf += GC[mu] @ sum(GC[nu] @ Wsl[nu] for nu in range(DIM)) @ GC[rho]                  # (h)
        out += xi*gf
        return out*SCALE_V
    return big(blk)
def modmat(M, p, ip):
    R, I = to_int(M)
    return np.mod(R + ip*I, p).astype(np.float64)
def mmul(A, B, p): return np.mod(A @ B, p)
def tr4(A, B, C, Dm, p):
    # reduce the elementwise products before summing (each < 2^40; a raw float64 sum over 352^2 terms would exceed 2^53)
    return int(np.mod(np.sum(np.mod(mmul(A, B, p) * mmul(C, Dm, p).T, p)), p))
e = np.eye(DIM, dtype=np.int64)
k = e[0]
def setup(H1, H2):
    """linear decompositions V(q,k,H) = V0 + sum_a q_a Va ; S9(p) = sum_a p_a Sa (complex, integer valued)"""
    Z = np.zeros(DIM, dtype=np.int64)
    V1_0 = vertex(Z, k, H1); V1_a = [vertex(e[a], k, H1) - V1_0 for a in range(DIM)]
    V2_0 = vertex(Z, -k, H2); V2_a = [vertex(e[a], -k, H2) - V2_0 for a in range(DIM)]
    Sa = [S9(e[a]) for a in range(DIM)]
    return V1_0, V1_a, V2_0, V2_a, Sa
def coeffs_mod(H1, H2, p, pre):
    ip = int(sp.sqrt_mod(-1, p))
    V1_0, V1_a, V2_0, V2_a, Sa = pre
    M = lambda X: modmat(X, p, ip)
    V10 = M(V1_0); V1 = [M(X) for X in V1_a]; V20 = M(V2_0); V2 = [M(X) for X in V2_a]; Sm = [M(X) for X in Sa]
    def lin(base, parts, vec):
        out = base.copy() if base is not None else np.zeros_like(parts[0])
        for a in range(DIM):
            if vec[a] % p: out = out + (vec[a] % p)*parts[a]
        return np.mod(out, p)
    xs = [0, 1, 2, 3, 4]
    table = []
    inv12 = pow(12, -1, p)
    for x in xs:
        cache = {}
        def f(l):
            l = tuple(int(v) for v in l)
            if l in cache: return cache[l]
            l = np.array(l, dtype=np.int64)
            q1 = l - x*k; q3 = l + (1 - x)*k
            F1 = lin(V10, V1, q1); F2 = lin(None, Sm, q1); F3 = lin(V20, V2, q3); F4 = lin(None, Sm, q3)
            val = tr4(F1, F2, F3, F4, p); cache[tuple(l)] = val; return val
        f0 = f(np.zeros(DIM, dtype=np.int64))
        c = [0]*DIM; d = [0]*DIM
        for a in range(DIM):
            E1 = (f(e[a]) + f(-e[a]))*pow(2, -1, p) % p
            E2 = (f(2*e[a]) + f(-2*e[a]))*pow(2, -1, p) % p
            d[a] = ((E2 - f0) - 4*(E1 - f0))*inv12 % p
            c[a] = ((E1 - f0) - d[a]) % p
        cab = {}
        for a in range(DIM):
            for b in range(a+1, DIM):
                P = (f(e[a]+e[b]) + f(-e[a]-e[b]) + f(e[a]-e[b]) + f(-e[a]+e[b]))*pow(4, -1, p) % p
                cab[(a, b)] = (P - f0 - c[a] - c[b] - d[a] - d[b]) % p
        c11 = c[0]; cperp = sum(c[1:]) % p
        C1 = d[0]; C2 = sum(cab[(0, i)] for i in range(1, DIM)) % p
        C3 = (3*sum(d[1:]) + sum(cab[(i, j)] for i in range(1, DIM) for j in range(i+1, DIM))) % p
        table.append([f0, c11, cperp, C1, C2, C3])
    return xs, table
def crt_sym(residues, mods):
    x, M = 0, 1
    for r, m in zip(residues, mods):
        # solve x' = x mod M, x' = r mod m
        t = ((r - x) * pow(M, -1, m)) % m
        x, M = x + M*t, M*m
    return x - M if x > M//2 else x
def exact_table(H1, H2):
    pre = setup(H1, H2)
    per = [coeffs_mod(H1, H2, p, pre) for p in PRIMES]
    xs = per[0][0]
    tab = [[crt_sym([per[j][1][ix][c] for j in range(len(PRIMES))], PRIMES) for c in range(6)] for ix in range(len(xs))]
    # consistency: CRT over all but the last prime must already agree (magnitude check, margin ~2^20)
    m = len(PRIMES) - 1
    tab3 = [[crt_sym([per[j][1][ix][c] for j in range(m)], PRIMES[:m]) for c in range(6)] for ix in range(len(xs))]
    assert tab == tab3, 'CRT not stable: increase primes'
    return xs, tab
# ---- symbolic assembly in eps ----
eps = sp.Symbol('epsilon'); xsym = sp.Symbol('x')
Dd = 11 - 2*eps; r = 10 - 2*eps; N = 10
def moments(scheme):
    if scheme == 'plane':
        return dict(A_par=1/Dd, A_perp=r/(N*Dd), B_pp=1/(Dd*(Dd+2)), B_pt=r/(N*Dd*(Dd+2)), B_tt=r*(r+2)/(N*(N+2)*Dd*(Dd+2)))
    # ambient strict: Wick contractions with delta (trace 11) and a D-dimensional scalar Gaussian,
    # <l_i l_j> = delta_ij l^2/D, <l_i l_j l_k l_m> = (dd+dd+dd) l^4/(D(D+2))  (= qed3_twoloop.py 'ambient')
    return dict(A_par=1/Dd, A_perp=1/Dd, B_pp=1/(Dd*(Dd+2)), B_pt=1/(Dd*(Dd+2)), B_tt=1/(Dd*(Dd+2)))
REF = sp.gamma(2 - Dd/2)*sp.beta(Dd/2 - 1, Dd/2 - 1)
def assemble(xs, tab, scheme):
    mo = moments(scheme)
    # interpolate each column in x
    cols = list(zip(*tab))
    polys = [sp.interpolate(list(zip(xs, col)), xsym) for col in cols]
    f0, c11, cperp, C1, C2, C3 = [sp.Poly(sp.expand(pp), xsym) for pp in polys]
    terms = {0: f0.as_expr(),
             1: mo['A_par']*c11.as_expr() + mo['A_perp']*cperp.as_expr(),
             2: 3*mo['B_pp']*C1.as_expr() + mo['B_pt']*C2.as_expr() + mo['B_tt']*C3.as_expr()}
    total = 0
    for s, expr in terms.items():
        Gs = sp.gamma(s + Dd/2)*sp.gamma(2 - s - Dd/2)/sp.gamma(Dd/2)
        P = sp.Poly(sp.expand(expr), xsym)
        for (n,), co in P.terms():
            Bn = sp.beta(n + s + Dd/2 - 1, s + Dd/2 - 1)
            total += co*sp.gammasimp(Gs*Bn/REF)
    return sp.factor(sp.simplify(total))
def symH(a, b):
    H = np.zeros((DIM, DIM), dtype=np.int64); H[a, b] += 1; H[b, a] += 1; return H
if __name__ == '__main__':
    rng = np.random.default_rng(2026)
    cases = []
    # gauge-contracted H1 = k zeta + zeta k with integer random zeta; H2 random symmetric integer
    for i in range(int(sys.argv[1]) if len(sys.argv) > 1 else 4):
        zeta = rng.integers(-2, 3, DIM); H1 = np.outer(k, zeta) + np.outer(zeta, k)
        R = rng.integers(-2, 3, (DIM, DIM)); H2 = R + R.T
        cases.append(('gauge', H1, H2))
    R = rng.integers(-2, 3, (DIM, DIM)); H1 = R + R.T; R = rng.integers(-2, 3, (DIM, DIM)); H2 = R + R.T
    cases.append(('control-nongauge', H1, H2))
    out = []
    for name, H1, H2 in cases:
        xs, tab = exact_table(H1, H2)
        res = {s: assemble(xs, tab, s) for s in ('plane', 'ambient')}
        lim = {s: sp.simplify(sp.limit(v, eps, 0)) for s, v in res.items()}
        print(name, '| plane:', res['plane'], '| ambient:', res['ambient'], '| eps->0:', lim, flush=True)
        out.append((name, H1.tolist(), H2.tolist(), str(res['plane']), str(res['ambient'])))
    canon = json.dumps(out)
    open('grav_rs_loop.out', 'w').write(canon + '\n')
    print('result sha256:', hashlib.sha256(canon.encode()).hexdigest())
