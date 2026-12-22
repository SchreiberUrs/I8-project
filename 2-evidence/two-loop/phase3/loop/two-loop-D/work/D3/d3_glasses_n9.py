"""
Track D, INSTR-D-0003, D3.1 variant (exact): the glasses subsector of d3_glasses.py on the plane H = span(e1, e2)
(dim H = 2, N = 9, r = 9 - 2 eps), external momentum k = e1 + e2 (k^2 = 2) inside H.  Parallel moments are exact
2-dimensional (independent between loops), the l1-l2 coupling enters only through the W-block (A, B as in d3_glasses.py
with N = 9).  Same schemes: plane (coupled), factorized, ambient, plane-B0.  Imports the rules of d3_glasses.py.
Run: python3 -B d3_glasses_n9.py
"""
import numpy as np, sympy as sp, json, hashlib, sys, time
exec(open('d3_glasses.py').read().rsplit("if __name__ == '__main__':", 1)[0])
HSET = [0, 1]; WSET = [a for a in range(DIM) if a not in HSET]; N9 = 9
K2 = e[0] + e[1]; KAPPA = 2
def contractions9(L1, L2, p):
    T10, T12 = L1; T20, T22 = L2
    out = {}
    Hi = np.array(HSET); Wi = np.array(WSET)
    trH = lambda T: np.mod(T[:, Hi, Hi].sum(axis=1), p)
    trW = lambda T: np.mod(T[:, Wi, Wi].sum(axis=1), p)
    for m1 in range(4):
        for m2 in range(4):
            out[('00', m1, m2)] = int(np.sum(np.mod(T10[m1]*T20[m2], p)) % p)
    for m1 in range(2):
        for m2 in range(4):
            out[('20par', m1, m2)] = int(np.sum(np.mod(trH(T12[m1])*T20[m2], p)) % p)
            out[('20tr', m1, m2)] = int(np.sum(np.mod(trW(T12[m1])*T20[m2], p)) % p)
    for m2 in range(2):
        for m1 in range(4):
            out[('02par', m1, m2)] = int(np.sum(np.mod(T10[m1]*trH(T22[m2]), p)) % p)
            out[('02tr', m1, m2)] = int(np.sum(np.mod(T10[m1]*trW(T22[m2]), p)) % p)
    for m1 in range(2):
        for m2 in range(2):
            a1, b1, a2, b2 = trH(T12[m1]), trW(T12[m1]), trH(T22[m2]), trW(T22[m2])
            out[('pp', m1, m2)] = int(np.sum(np.mod(a1*a2, p)) % p)
            out[('pt', m1, m2)] = int(np.sum(np.mod(a1*b2, p)) % p)
            out[('tp', m1, m2)] = int(np.sum(np.mod(b1*a2, p)) % p)
            out[('tt', m1, m2)] = int(np.sum(np.mod(b1*b2, p)) % p)
            out[('x', m1, m2)] = int(np.sum(np.mod(T12[m1][:, Wi][:, :, Wi]*T22[m2][:, Wi][:, :, Wi], p)) % p)
    return out
def exact_Z9(H1, H2):
    per = []
    pre1 = loop_pre(H1, K2); pre2 = loop_pre(H2, -K2)
    for p in PR:
        per.append(contractions9(loop_data(pre1, K2, p), loop_data(pre2, -K2, p), p))
    keys = list(per[0].keys())
    Z = {kk: crt_sym([pp[kk] for pp in per], PR) for kk in keys}
    Zm = {kk: crt_sym([pp[kk] for pp in per[:-1]], PR[:-1]) for kk in keys}
    assert Z == Zm, 'CRT not stable'
    return Z
rr9 = N9 - 2*eps
def coeffs9(sch):
    Rr = (rr9/Dd)**2
    if sch == 'ambient': return dict(apar=1/Dd, atr=1/Dd, bpp=1/Dd**2, bpt=1/Dd**2, A=1/Dd**2, B=0)
    c = dict(apar=1/Dd, atr=rr9/(N9*Dd), bpp=1/Dd**2, bpt=(1/Dd)*(rr9/(N9*Dd)))
    Ap = Rr*(rr9*N9 + rr9 - 2)/(rr9*N9*(N9-1)*(N9+2)); Bp = Rr*(N9 - rr9)/(rr9*N9*(N9-1)*(N9+2))
    c.update({'plane': dict(A=Ap, B=Bp), 'factorized': dict(A=Rr/N9**2, B=0), 'plane-B0': dict(A=Ap, B=0)}[sch])
    return c
def assemble9(Z, sch):
    c = coeffs9(sch); tot = 0
    R = lambda s, m: Rf(s, m)*KAPPA**s
    for m1 in range(4):
        for m2 in range(4): tot += R(0, m1)*R(0, m2)*Z[('00', m1, m2)]
    for m1 in range(2):
        for m2 in range(4): tot += R(1, m1)*R(0, m2)*(c['apar']*Z[('20par', m1, m2)] + c['atr']*Z[('20tr', m1, m2)])
    for m2 in range(2):
        for m1 in range(4): tot += R(0, m1)*R(1, m2)*(c['apar']*Z[('02par', m1, m2)] + c['atr']*Z[('02tr', m1, m2)])
    for m1 in range(2):
        for m2 in range(2):
            tot += R(1, m1)*R(1, m2)*(c['bpp']*Z[('pp', m1, m2)] + c['bpt']*(Z[('pt', m1, m2)] + Z[('tp', m1, m2)]) + c['A']*Z[('tt', m1, m2)] + 2*c['B']*Z[('x', m1, m2)])
    return sp.factor(sp.cancel(sp.together(tot)))
if __name__ == '__main__':
    t0 = time.time(); rng = np.random.default_rng(97); cases = []
    for i in range(2):
        zeta = rng.integers(-2, 3, DIM); H1 = np.outer(K2, zeta) + np.outer(zeta, K2)
        R_ = rng.integers(-2, 3, (DIM, DIM)); H2 = R_ + R_.T
        cases.append(('gauge-N9', H1, H2))
    R_ = rng.integers(-2, 3, (DIM, DIM)); H1 = R_ + R_.T; R_ = rng.integers(-2, 3, (DIM, DIM)); H2 = R_ + R_.T
    cases.append(('control-nongauge-N9', H1, H2))
    out = []
    for name, H1, H2 in cases:
        Z = exact_Z9(H1, H2)
        res = {s: assemble9(Z, s) for s in SCHEMES}
        lim = {s: sp.limit(v, eps, 0) for s, v in res.items()}
        print(name, '|', ' | '.join(f'{s}: {res[s]}' for s in SCHEMES), '| eps->0:', lim, f'| {time.time()-t0:.0f}s', flush=True)
        out.append((name, H1.tolist(), H2.tolist(), {kk[0]+'_'+str(kk[1])+str(kk[2]): v for kk, v in Z.items()}, {s: str(res[s]) for s in SCHEMES}))
    canon = json.dumps(out, sort_keys=True)
    open('d3_glasses_n9.out', 'w').write(canon + '\n')
    print('result sha256:', hashlib.sha256(canon.encode()).hexdigest())
