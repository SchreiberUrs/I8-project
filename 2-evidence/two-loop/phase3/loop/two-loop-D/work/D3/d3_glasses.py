"""
Track D, INSTR-D-0003, D3.1 (exact; eps-exact assembly).
Two-loop CJS subsector: O(lambda) part of the gravitino-sector graviton two-point function from the
four-gravitino contact term  lambda e S_{a,mu nu} S^{a,mu nu}  (torsion squared; part of the CJS four-fermion terms via R(omega)),
  S_{a,mu nu} = psibar_mu Gamma_a psi_nu - psibar_nu Gamma_a psi_mu   (the CJS gravitino torsion bilinear, T^a_{mu nu} ~ psibar_mu Gamma^a psi_nu).
  [Two other CJS bilinears were tried first and rejected as non-discriminating (see REPORT-D-0003):
   J = psibar Gamma^(6) psi + 12 psibar Gamma^(2) psi (odd gamma count in the bubble: the one-point integrand is parity-odd
   and vanishes for gauge modes by trace counting), and B_{mab} = psibar Gamma^{nu rho m a b} psi (its covariant one-point
   function vanishes identically; gauge cases are zero in every scheme).]
Dirac gravitino, flavour-diagonal ("direct") contraction.  Background covariance holds for every lambda, so this
part is separately transverse.  Surviving graphs: "glasses" = two gravitino bubbles (one background graviton each)
joined at the contact vertex; all other graphs contain a fermion tadpole and vanish exactly (odd integrand, even weight).
  Sigma(H1,H2) = int int  w(l1,l2)  sum_c j1_c(l1) j2_c(l2),   j_c = tr(Gamma_c S(q_out) V(q_in,k,H) S(q_in)), c = (a, mu<nu),
gravitino rules (vertex, xi = -9/4 propagator) imported from grav_rs_loop.py (REPORT-D-0002).
Weights / moment rules (H = span(e1) contains k = e1, W = span(e2..e11), N = 10, D = 11 - 2 eps, r = N - 2 eps):
  'plane'      coupled weight [det Gram(P_W l1, P_W l2)]^(-eps): exact O(10) reduction in W + Baikov (transverse dim r);
               (2,2)-transverse moments  A dd + B (dd+dd),  A = R (rN+r-2)/(rN(N-1)(N+2)),  B = R (N-r)/(rN(N-1)(N+2)),
               R = (r/D)^2  (= THEORY-D1 K(x)Q Wishart rule with nu = r; checked in d3_moments_check.py).
  'factorized' product of one-loop plane weights |l1W|^(-2eps)|l2W|^(-2eps): same but A = R/N^2, B = 0.
  'ambient'    strict Wick (delta trace 11), D-dim scalar measure, no l1-l2 cross pairs (no common propagator).
  'plane-B0'   regulator mutation: plane A but B = 0 (not a genuine weight: violates l1W^2 l2W^2 pointwise).
Only even loop-momentum degrees survive (n_i in {0,2}); everything else integrates to zero by l_i -> -l_i.
Exact: integrand coefficients mod 7 primes = 1 mod 4 (i -> sqrt(-1)), CRT with 6-vs-7 stability assertion.
Run: python3 -B d3_glasses.py
"""
import numpy as np, sympy as sp, json, hashlib, sys, itertools, time
from scipy import sparse
src = open('grav_rs_loop.py').read().split("if __name__ == '__main__':")[0]
exec(src)
WSIGN = 1
vsrc = src[src.index('def vertex('):src.index('def modmat(')]
vsrc = vsrc.replace("w = 0.5*(", "w = WSIGN*0.5*(")
exec(vsrc)                                   # vertex() with a spin-connection sign switch (mutation control)
PR = [1048573, 1048549, 1048517, 1048433, 1048361, 1048357, 1048309]
for p in PR: assert sp.isprime(p) and p % 4 == 1
COMPS = [(aa, mu, nu) for aa in range(DIM) for mu in range(DIM) for nu in range(mu+1, DIM)]   # 605 components of S_{a,mu nu}
def build_J():
    """S_{a, mu nu} = psibar_mu Gamma_a psi_nu - psibar_nu Gamma_a psi_mu   (the CJS gravitino-torsion bilinear, T^a_{mu nu} ~ psibar_mu Gamma^a psi_nu)"""
    rows, cols, vr, vi = [], [], [], []
    for ci, (aa, mu, nu) in enumerate(COMPS):
        G = np.zeros((32*DIM, 32*DIM), complex)
        G[32*mu:32*mu+32, 32*nu:32*nu+32] += GC[aa]
        G[32*nu:32*nu+32, 32*mu:32*mu+32] -= GC[aa]
        R_, I_ = to_int(G)
        nz = np.nonzero((R_ != 0) | (I_ != 0))
        rows += [ci]*len(nz[0]); cols += list(nz[0]*(32*DIM) + nz[1]); vr += list(R_[nz]); vi += list(I_[nz])
    return np.array(rows), np.array(cols), np.array(vr, dtype=np.int64), np.array(vi, dtype=np.int64)
JR, JC, JVR, JVI = build_J()
def Jmat(p, ip):
    vals = np.mod(JVR + ip*JVI, p)
    return sparse.csr_matrix((vals, (JR, JC)), shape=(len(COMPS), (32*DIM)**2), dtype=np.int64)
SA_FLOAT = [S9(e[a]) for a in range(DIM)]
def loop_pre(H, kv):
    Z = np.zeros(DIM, dtype=np.int64)
    V0 = vertex(Z, kv, H)
    return V0, [vertex(e[a], kv, H) - V0 for a in range(DIM)]
def loop_data(pre, kv, p):
    """per loop: T0[m][c] (x^m coefficient, m=0..3) and T2[m][c,a,b] (m=0,1), all mod p"""
    ip = int(sp.sqrt_mod(-1, p))
    M = lambda X: modmat(X, p, ip)
    Z = np.zeros(DIM, dtype=np.int64)
    V0 = M(pre[0]); Va = [M(X) for X in pre[1]]
    Sa = [M(X) for X in SA_FLOAT]
    Pj = Jmat(p, ip)
    def lin(base, parts, vec):
        out = base.copy() if base is not None else np.zeros_like(parts[0])
        for a in range(DIM):
            if vec[a] % p: out = out + (vec[a] % p)*parts[a]
        return np.mod(out, p)
    def f(l, x):
        qi = l - x*kv; qo = l + (1 - x)*kv
        Mt = mmul(mmul(lin(None, Sa, qo), lin(V0, Va, qi), p), lin(None, Sa, qi), p)
        v = Mt.T.astype(np.int64).reshape(-1)
        return np.mod(Pj @ v, p)                         # j_c, c = 0..329
    f0 = [f(Z, x) for x in range(4)]
    # x-interpolation of T0 (degree 3): solve Vandermonde mod p
    Vd = sp.Matrix([[x**m for m in range(4)] for x in range(4)]).inv_mod(p)
    Vd = np.array(Vd.tolist(), dtype=object)
    F0 = np.array(f0, dtype=object)
    T0 = [np.array([int(sum(Vd[m, x]*F0[x, c] for x in range(4)) % p) for c in range(len(COMPS))], dtype=np.int64) for m in range(4)]
    T2v = []
    for x in (0, 1):
        q = np.zeros((len(COMPS), DIM, DIM), dtype=np.int64)
        fz = f0[x]; i2 = pow(2, -1, p)
        E1 = []
        for a in range(DIM):
            E1.append(np.mod((f(e[a], x) + f(-e[a], x))*i2 - fz, p)); q[:, a, a] = E1[a]
        for a in range(DIM):
            for b in range(a+1, DIM):
                Pab = np.mod((f(e[a]+e[b], x) + f(-e[a]-e[b], x))*i2, p)
                qab = np.mod(Pab - fz - E1[a] - E1[b], p)            # coefficient of l_a l_b
                h = np.mod(qab*i2, p); q[:, a, b] = h; q[:, b, a] = h  # symmetric tensor entries
        T2v.append(q)
    T2 = [T2v[0], np.mod(T2v[1] - T2v[0], p)]
    return T0, T2
def contractions(L1, L2, p):
    T10, T12 = L1; T20, T22 = L2
    out = {}
    W = slice(1, DIM)
    for m1 in range(4):
        for m2 in range(4):
            out[('00', m1, m2)] = int(np.sum(np.mod(T10[m1]*T20[m2], p)) % p)
    for m1 in range(2):
        par1 = T12[m1][:, 0, 0]; tr1 = np.mod(np.einsum('caa->c', T12[m1][:, W, W]), p)
        for m2 in range(4):
            out[('20par', m1, m2)] = int(np.sum(np.mod(par1*T20[m2], p)) % p)
            out[('20tr', m1, m2)] = int(np.sum(np.mod(tr1*T20[m2], p)) % p)
    for m2 in range(2):
        par2 = T22[m2][:, 0, 0]; tr2 = np.mod(np.einsum('caa->c', T22[m2][:, W, W]), p)
        for m1 in range(4):
            out[('02par', m1, m2)] = int(np.sum(np.mod(T10[m1]*par2, p)) % p)
            out[('02tr', m1, m2)] = int(np.sum(np.mod(T10[m1]*tr2, p)) % p)
    for m1 in range(2):
        par1 = T12[m1][:, 0, 0]; tr1 = np.mod(np.einsum('caa->c', T12[m1][:, W, W]), p)
        for m2 in range(2):
            par2 = T22[m2][:, 0, 0]; tr2 = np.mod(np.einsum('caa->c', T22[m2][:, W, W]), p)
            out[('pp', m1, m2)] = int(np.sum(np.mod(par1*par2, p)) % p)
            out[('pt', m1, m2)] = int(np.sum(np.mod(par1*tr2, p)) % p)
            out[('tp', m1, m2)] = int(np.sum(np.mod(tr1*par2, p)) % p)
            out[('tt', m1, m2)] = int(np.sum(np.mod(tr1*tr2, p)) % p)
            out[('x', m1, m2)] = int(np.sum(np.mod(T12[m1][:, W, W]*T22[m2][:, W, W], p)) % p)
    return out
def exact_Z(H1, H2):
    per = []
    pre1 = loop_pre(H1, k); pre2 = loop_pre(H2, -k)
    for p in PR:
        L1 = loop_data(pre1, k, p); L2 = loop_data(pre2, -k, p)
        per.append(contractions(L1, L2, p))
    keys = list(per[0].keys())
    Z = {kk: crt_sym([pp[kk] for pp in per], PR) for kk in keys}
    Zm = {kk: crt_sym([pp[kk] for pp in per[:-1]], PR[:-1]) for kk in keys}
    assert Z == Zm, 'CRT not stable'
    return Z
eps = sp.Symbol('epsilon'); Dd = 11 - 2*eps; N = 10; rr = N - 2*eps
def Rf(s, m):
    h = Dd/2
    return sp.rf(h, s)/sp.rf(2 - s - h, s)*sp.rf(h - 1, m + s)*sp.rf(h - 1, s)/sp.rf(Dd - 2, m + 2*s)
def scheme_coeffs(sch):
    Rr = (rr/Dd)**2
    if sch == 'ambient':
        return dict(apar=1/Dd, atr=1/Dd, bpp=1/Dd**2, bpt=1/Dd**2, A=1/Dd**2, B=0)
    c = dict(apar=1/Dd, atr=rr/(N*Dd), bpp=1/Dd**2, bpt=(1/Dd)*(rr/(N*Dd)))
    if sch == 'plane':
        c.update(A=Rr*(rr*N + rr - 2)/(rr*N*(N-1)*(N+2)), B=Rr*(N - rr)/(rr*N*(N-1)*(N+2)))
    elif sch == 'factorized':
        c.update(A=Rr/N**2, B=0)
    elif sch == 'plane-B0':
        c.update(A=Rr*(rr*N + rr - 2)/(rr*N*(N-1)*(N+2)), B=0)
    return c
def assemble(Z, sch):
    c = scheme_coeffs(sch); tot = 0
    for m1 in range(4):
        for m2 in range(4):
            tot += Rf(0, m1)*Rf(0, m2)*Z[('00', m1, m2)]
    for m1 in range(2):
        for m2 in range(4):
            tot += Rf(1, m1)*Rf(0, m2)*(c['apar']*Z[('20par', m1, m2)] + c['atr']*Z[('20tr', m1, m2)])
    for m2 in range(2):
        for m1 in range(4):
            tot += Rf(0, m1)*Rf(1, m2)*(c['apar']*Z[('02par', m1, m2)] + c['atr']*Z[('02tr', m1, m2)])
    for m1 in range(2):
        for m2 in range(2):
            tot += Rf(1, m1)*Rf(1, m2)*(c['bpp']*Z[('pp', m1, m2)] + c['bpt']*(Z[('pt', m1, m2)] + Z[('tp', m1, m2)])
                                        + c['A']*Z[('tt', m1, m2)] + 2*c['B']*Z[('x', m1, m2)])
    return sp.factor(sp.cancel(sp.together(tot)))
SCHEMES = ('plane', 'factorized', 'ambient', 'plane-B0')
if __name__ == '__main__':
    t0 = time.time()
    rng = np.random.default_rng(31)
    cases = []
    for i in range(4):
        zeta = rng.integers(-2, 3, DIM); H1 = np.outer(k, zeta) + np.outer(zeta, k)
        R = rng.integers(-2, 3, (DIM, DIM)); H2 = R + R.T
        cases.append(('gauge', H1, H2, 1))
    R = rng.integers(-2, 3, (DIM, DIM)); H1 = R + R.T; R = rng.integers(-2, 3, (DIM, DIM)); H2 = R + R.T
    cases.append(('control-nongauge', H1, H2, 1))
    zeta = rng.integers(-2, 3, DIM); H1 = np.outer(k, zeta) + np.outer(zeta, k)
    R = rng.integers(-2, 3, (DIM, DIM)); H2 = R + R.T
    cases.append(('mutation-wsign-gauge', H1, H2, -1))
    only = sys.argv[1:] and int(sys.argv[1])
    if only: cases = cases[:only]
    out = []
    for name, H1, H2, ws in cases:
        WSIGN = ws
        Z = exact_Z(H1, H2)
        res = {s: assemble(Z, s) for s in SCHEMES}
        lim = {s: sp.limit(v, eps, 0) for s, v in res.items()}
        print(name, '|', ' | '.join(f'{s}: {res[s]}' for s in SCHEMES), '| eps->0:', lim, f'| {time.time()-t0:.0f}s', flush=True)
        out.append((name, H1.tolist(), H2.tolist(), ws, {kk[0]+'_'+str(kk[1])+str(kk[2]): v for kk, v in Z.items()}, {s: str(res[s]) for s in SCHEMES}))
    canon = json.dumps(out, sort_keys=True)
    open('d3_glasses.out', 'w').write(canon + '\n')
    print('result sha256:', hashlib.sha256(canon.encode()).hexdigest())
