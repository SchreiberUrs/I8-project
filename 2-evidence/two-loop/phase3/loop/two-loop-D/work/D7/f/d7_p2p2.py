"""Track D, INSTR-D-0007 (D7.1): fused evaluator for the doubly crossed piece [P2P2] (route (a) of REPORT-D-0006).
   [P2P2] = sum_{vertex terms} sum_{t,u} c_t c_u sum_{mu nu rho sig} sum_C om_C tau_C(R_t gRx^mu S_B^{nu rho} gLy^sig L_u) tau_C(R_u gRy^rho S_A^{sig mu} gLx^nu L_t)
(the same quantity as d6_p2p2.fast_p2p2_tau, which equals 2^(1+nC) brute(a = 0, b = 1)).
 1. H-gammas are absorbed into the lines: sum_mu (H Gamma)^mu (x) T^mu = sum_a Gamma^a (x) sum_mu H_{mu a} T^mu.
 2. The C-line factors (gammas Gamma^a and slashes qslash) are anticommuted outward past the sandwich gammas:
      f1...fk Gamma^mu = (-1)^k Gamma^mu f1...fk + sum_j 2 (-1)^(k-j) f_j^mu f1..^fj..fk,
      Gamma^sig g1...gm = (-1)^m g1...gm Gamma^sig + sum_j 2 (-1)^(j-1) g_j^sig g1..^gj..gm,
    so all factors act on the 121 tau-blocks of a line (d6_tau kernels), never on the 11^4 sandwiches; a contracted term carries the
    index on a vector (q or e_a), which contracts the matching index of the other line.
 3. For each slot pattern, all terms are batched into one call of the C kernel d7_fused.fused4 (sandwiches as on-the-fly signed
    permutations, term dimension innermost, exact integer dot products, one reduction per Clifford index).
Run (validation against the reference evaluator and the brute force): python3 -B d7_p2p2.py"""
import numpy as np, ctypes, os, time
TIM = {}
def _tic(k, t0): TIM[k] = TIM.get(k, 0) + time.perf_counter() - t0
import d6_fast as F
from d6_tau import iL, iR, phL, phR, _ptr, SUBS
NS = F.__dict__; DIM = 11
_LIB = None
def _lib():
    global _LIB
    if _LIB is None:
        so = os.path.join(os.path.dirname(os.path.abspath(__file__)), os.environ.get('D7_LIB', 'd7_fused.so'))
        if not os.path.exists(so): os.system('gcc -O3 -shared -fPIC -o "%s" "%s"' % (so, so[:-3] + '.c'))
        _LIB = ctypes.CDLL(so); _LIB.fused4.restype = None
    return _LIB
def _ex(ph):
    e = np.zeros(ph.shape, dtype=np.int64)
    e[np.isclose(ph, 1j)] = 1; e[np.isclose(ph, -1)] = 2; e[np.isclose(ph, -1j)] = 3
    assert np.all(np.isclose(ph, 1) | np.isclose(ph, 1j) | np.isclose(ph, -1) | np.isclose(ph, -1j))
    return e
_TAB = {}
def tables(T):
    if T.p not in _TAB:
        om = np.mod(T.om.astype(np.int64), T.p); ip = T.ip
        omp = np.stack([om, om*ip % T.p, (T.p - om) % T.p, (T.p - om*ip % T.p) % T.p]).astype(np.int64)
        _TAB[T.p] = dict(iL=np.ascontiguousarray(iL, dtype=np.int64), eL=_ex(phL), iR=np.ascontiguousarray(iR, dtype=np.int64),
                         eR=_ex(phR), omp=np.ascontiguousarray(omp), grade=np.array([len(A) for A in SUBS], dtype=np.int64))
    return _TAB[T.p]
def fused4(T, X, Y, flags):
    """X: (P, nnu, nrho, NPT, 1024), Y: (P, nsig, nmu, NPT, 1024) int64 in [0,p); flags (gmu, gsig, grho, gnu); returns (NPT,)"""
    tb = tables(T); P, NPT = X.shape[0], X.shape[3]
    Xc = np.ascontiguousarray(X.transpose(1, 2, 4, 3, 0), dtype=np.uint32)
    Yc = np.ascontiguousarray(Y.transpose(1, 2, 4, 3, 0), dtype=np.uint32)
    out = np.zeros(NPT, dtype=np.int64); up = ctypes.POINTER(ctypes.c_uint32)
    _lib().fused4(Xc.ctypes.data_as(up), Yc.ctypes.data_as(up), ctypes.c_int64(NPT), ctypes.c_int64(P), *[ctypes.c_int64(int(f)) for f in flags],
                  _ptr(tb['iL']), _ptr(tb['eL']), _ptr(tb['iR']), _ptr(tb['eR']), _ptr(tb['omp']), _ptr(tb['grade']), ctypes.c_int64(T.p), _ptr(out))
    return out
def _pack(arrs, B, p):
    """list of P arrays (n1, n2, B, 1024) int64 >= 0 -> (n1, n2, 1024, B, P) uint32 mod p (C routine d7_fused.pack)"""
    n1, n2 = arrs[0].shape[:2]; P = len(arrs)
    out = np.empty((n1, n2, 1024, B, P), dtype=np.uint32)
    ptrs = (ctypes.POINTER(ctypes.c_int64)*P)(*[a.ctypes.data_as(ctypes.POINTER(ctypes.c_int64)) for a in arrs])
    _lib().pack(ptrs, ctypes.c_int64(P), ctypes.c_int64(n1*n2), ctypes.c_int64(B), ctypes.c_int64(p), out.ctypes.data_as(ctypes.POINTER(ctypes.c_uint32)))
    return out
def fused4c(T, Xc, Yc, flags):
    """Xc: (nnu, nrho, 1024, NPT, P), Yc: (nsig, nmu, 1024, NPT, P) uint32 in [0,p), C-contiguous"""
    tb = tables(T); NPT, P = Xc.shape[3], Xc.shape[4]
    out = np.zeros(NPT, dtype=np.int64); up = ctypes.POINTER(ctypes.c_uint32)
    _lib().fused4(Xc.ctypes.data_as(up), Yc.ctypes.data_as(up), ctypes.c_int64(NPT), ctypes.c_int64(P), *[ctypes.c_int64(int(f)) for f in flags],
                  _ptr(tb['iL']), _ptr(tb['eL']), _ptr(tb['iR']), _ptr(tb['eR']), _ptr(tb['omp']), _ptr(tb['grade']), ctypes.c_int64(T.p), _ptr(out))
    return out
def _vec(f, B, p):
    if f[0] == 'g': v = np.zeros((B, DIM), dtype=np.int64); v[:, f[1]] = 1; return v
    return np.mod(np.round(f[1]).astype(np.int64), p)
def expand_left(fs):            # R Gamma^mu,  R = f1..fk
    k = len(fs); out = [((-1)**k, None, fs)]
    for j in range(1, k + 1): out.append((2*(-1)**(k - j), fs[j - 1], fs[:j - 1] + fs[j:]))
    return out
def expand_right(fs):           # Gamma^sig L,  L = g1..gm
    m = len(fs); out = [((-1)**m, None, fs)]
    for j in range(1, m + 1): out.append((2*(-1)**(j - 1), fs[j - 1], fs[:j - 1] + fs[j:]))
    return out
def _key(fs): return tuple((f[0], f[1]) if f[0] == 'g' else ('p', id(f[1])) for f in fs)
def fast_p2p2_fused(G, g, pts, stats=None):
    """all points of the batch at once (term structure is point-independent); returns (B,) values mod p"""
    p = G.p; T = F.getT(p); B = len(pts)
    ins, segA, segB, segC = NS['build'](g); MAP = NS['family_map'](segA + segB + segC)
    hx = ins['x'][0] if ins['x'] else None; hy = ins['y'][0] if ins['y'] else None
    mom = NS['kin'](pts, MAP)
    xo, yo = F._terms(G, mom, ins, segC, hx, hy, B)
    SAf = NS['line_full'](G, mom, segA, ins['A']); SBf = NS['line_full'](G, mom, segB, ins['B'])
    blk = lambda M: np.ascontiguousarray(np.mod(M, p).reshape(B, DIM, 32, DIM, 32).transpose(1, 3, 0, 2, 4))
    tA = T.tau(blk(SAf)); tB = T.tau(blk(SBf))               # tA[sig, mu, b, :], tB[nu, rho, b, :]
    del SAf, SBf
    batch = {}; ci = 0; XS = {}; YS = {}
    for L, gLx, gRx in xo:
        for R, gLy, gRy in yo:
            ci += 1
            A1 = tA; B1 = tB
            if gRx is not None: A1 = np.mod(np.einsum('smbk,ma->sabk', A1, G.H[gRx].astype(np.int64) % p), p)
            if gLy is not None: A1 = np.mod(np.einsum('smbk,sa->ambk', A1, G.H[gLy].astype(np.int64) % p), p)
            if gRy is not None: B1 = np.mod(np.einsum('nrbk,ra->nabk', B1, G.H[gRy].astype(np.int64) % p), p)
            if gLx is not None: B1 = np.mod(np.einsum('nrbk,na->arbk', B1, G.H[gLx].astype(np.int64) % p), p)
            # B side: X_{t,i,u,j} = tau(R_t^(i) B1 L_u^(j));  A side: Y_{u,i',t,j'} = tau(R_u^(i') A1 L_t^(j'))
            # factor applications with prefix (right) / suffix (left) sharing: tau(base f1..fk) = rg/rp(tau(base f1..f_{k-1}), f_k),
            # tau(f1..fk base) = lg/lp(f1, tau(f2..fk base))
            cache = {}
            def ar(bk, base, fs):
                k = ('R', bk, _key(fs))
                if k not in cache: cache[k] = base if not fs else T.apply_right(ar(bk, base, fs[:-1]), [fs[-1]])
                return cache[k]
            def al(bk, base, fs):
                k = ('L', bk, _key(fs))
                if k not in cache: cache[k] = base if not fs else T.apply_left(al(bk, base, fs[1:]), [fs[0]])
                return cache[k]
            BR = {}
            for cu, Lu, Ru in R:
                for jc, wsig, Lr in expand_right(Lu):
                    k = _key(Lr)
                    if k not in BR: BR[k] = ar('B', B1, Lr)
            AR = {}
            for ct, Lt, Rt in L:
                for jc, wnu, Lr in expand_right(Lt):
                    k = _key(Lr)
                    if k not in AR: AR[k] = ar('A', A1, Lr)
            XL = {}; YL = {}; XC = {}; YC = {}
            wk = lambda w: None if w is None else _key([w])
            for ct, Lt, Rt in L:
                for cu, Lu, Ru in R:
                    c0 = np.mod(np.asarray(ct, dtype=np.int64)*np.asarray(cu, dtype=np.int64), p)
                    for ic, wmu, Rl in expand_left(Rt):
                        for jc, wsig, Lr in expand_right(Lu):
                            kx = (_key(Rl), _key(Lr))
                            if kx not in XL: XL[kx] = al(('B', _key(Lr)), BR[_key(Lr)], Rl)
                            for ic2, wrho, Rl2 in expand_left(Ru):
                                for jc2, wnu, Lr2 in expand_right(Lt):
                                    ky = (_key(Rl2), _key(Lr2))
                                    if ky not in YL: YL[ky] = al(('A', _key(Lr2)), AR[_key(Lr2)], Rl2)
                                    # contractions: nu (B first index) by wnu, rho (B second) by wrho; sig (A first) by wsig, mu (A second) by wmu
                                    _t0 = time.perf_counter()
                                    kxc = (kx, wk(wnu), wk(wrho))
                                    if kxc not in XC:
                                        X = XL[kx]
                                        if wnu is not None: X = X[wnu[1]][None] if wnu[0] == 'g' else np.mod(np.einsum('nrbk,bn->rbk', X, _vec(wnu, B, p))[None], p)
                                        if wrho is not None: X = X[:, wrho[1]][:, None] if wrho[0] == 'g' else np.mod(np.einsum('nrbk,br->nbk', X, _vec(wrho, B, p))[:, None], p)
                                        XC[kxc] = X
                                    kyc = (ky, wk(wsig), wk(wmu))
                                    if kyc not in YC:
                                        Y = YL[ky]
                                        if wsig is not None: Y = Y[wsig[1]][None] if wsig[0] == 'g' else np.mod(np.einsum('smbk,bs->mbk', Y, _vec(wsig, B, p))[None], p)
                                        if wmu is not None: Y = Y[:, wmu[1]][:, None] if wmu[0] == 'g' else np.mod(np.einsum('smbk,bm->sbk', Y, _vec(wmu, B, p))[:, None], p)
                                        YC[kyc] = Y
                                    _tic('contract', _t0)
                                    coef = np.mod(c0*(ic*jc*ic2*jc2 % p), p)
                                    flags = (wmu is None, wsig is None, wrho is None, wnu is None)
                                    batch.setdefault(flags, []).append(((ci, kxc), (ci, kyc), coef))
                                    XS[(ci, kxc)] = XC[kxc]; YS[(ci, kyc)] = YC[kyc]
                                    if stats is not None: stats.setdefault(flags, [0, 0]); stats[flags][0] += 1
    # bilinearity: per slot pattern, terms sharing an X (or a Y, whichever gives fewer groups) are summed on the other side first
    val = np.zeros(B, dtype=np.int64)
    for flags, terms in batch.items():
        _t1 = time.perf_counter()
        nx = len({a for a, b, c in terms}); ny = len({b for a, b, c in terms}); grp = {}
        byx = nx <= ny
        for a, b, c in terms:
            k, other, mult = (a, b, YS) if byx else (b, a, XS)
            add = c[None, None, :, None]*mult[other]                   # < 2^41; sums of < 2^22 terms stay below 2^63
            if k in grp: grp[k][1] += add
            else: grp[k] = [other, add]
        _tic('group', _t1); _t1 = time.perf_counter()
        keys = list(grp); P = len(keys)
        sx = (XS[keys[0]] if byx else grp[keys[0]][1]).shape; sy = (grp[keys[0]][1] if byx else YS[keys[0]]).shape
        xs = [np.ascontiguousarray(XS[k] if byx else grp[k][1], dtype=np.int64) for k in keys]
        ys = [np.ascontiguousarray(grp[k][1] if byx else YS[k], dtype=np.int64) for k in keys]
        Xc = _pack(xs, B, p); Yc = _pack(ys, B, p)
        _tic('fill', _t1); _t1 = time.perf_counter()
        val = np.mod(val + fused4c(T, Xc, Yc, flags), p)
        _tic('kernel', _t1)
        if stats is not None: stats[flags][1] = P
    return val
if __name__ == '__main__':
    import d6_p2p2 as Q
    H, ms = NS['case_H2']('gauge1'); G = NS['Grav'](1048573, H, ms); rng = np.random.default_rng(29); ok = True
    for g, npt in [(('A', 'B', None), 4), (('x', 'y', None), 2), (('A', 'C', None), 3), (('C', 'x', None), 2)]:
        pts = rng.integers(-4, 5, (npt, 9)); st = {}
        t0 = time.time(); f = fast_p2p2_fused(G, g, pts, st); t1 = time.time()
        r = Q.fast_p2p2_tau(G, g, pts); t2 = time.time()
        same = bool(np.array_equal(np.mod(f, G.p), np.mod(r, G.p))); ok &= same
        print(g, '[P2P2] fused == reference (d6_p2p2, = brute):', same, ' fused %.2fs/pt  reference %.1fs/pt' % ((t1 - t0)/npt, (t2 - t1)/npt),
              ' terms -> kernel batch size by slot pattern', {''.join('1' if x else '0' for x in k): tuple(v) for k, v in st.items()}, flush=True)
    print('ALL AGREE' if ok else 'MISMATCH')
