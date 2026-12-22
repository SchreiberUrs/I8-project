"""
Track D, INSTR-D-0006 (D6.1): tau-space (Clifford-basis) evaluators for the gravitino-Pauli pieces.
Same formulas as d5_core.fast_p1p1 / fast_p1p2 (validated there against the 352-dim brute force), but the C-line kernel
core = sum_{t,u} c_t c_u tr[F4(R_t S_B L_u) R_u S_A L_t] is evaluated in the Clifford basis (d6_tau.Tau.core), and the vector-index
sums of [P1P2] act on tau-vectors by signed permutations (Gamma^mu) instead of 32x32 products.
Run: imported by d6_gen.py; self-test against d5_core (numpy) evaluators: python3 -B d6_fast.py
"""
import numpy as np
exec(open('d6_core.py').read())
from d6_tau import Tau, TauC, _ptr
import ctypes
_TAUS = {}
def getT(p):
    if p not in _TAUS: _TAUS[p] = TauC(p)
    return _TAUS[p]
def _terms(G, mom, ins, segC, hx, hy, B):
    """C-line / vertex term lists in factor form: (coef (B,), Lfactors, Rfactors); left = x side, right = y side"""
    p = G.p; F = G.F; one = np.ones(B, dtype=np.int64)
    def pi_terms(seg):
        q = mom(seg); q2 = np.mod(np.einsum('bn,bn->b', q, q), p).astype(np.int64); qf = np.mod(q, p).astype(np.float64)
        return [(q2, [], []), ((p - 1)*one, [('p', qf)], [('p', qf)])]
    def v_terms(lab): return [(np.mod(c, p)*one, [('g', a)], [('g', b_)]) for c, a, b_ in F.Hterms[lab]]
    def vt_terms(lab):
        tr = int(np.trace(F.H[lab])); c0, s = (1, 1) if F.msign == 1 else (3, -1)
        return [(np.mod(c0*tr, p)*one, [], [])] + [(np.mod(s*c, p)*one, [('g', a)], [('g', b_)]) for c, a, b_ in F.Hterms[lab]]
    def compose(outer, inner): return [(np.mod(cu*ct, p), Lu + Lt, Rt + Ru) for cu, Lu, Ru in outer for ct, Lt, Rt in inner]
    def scal(c, terms): return [(np.mod(c*t, p), L, R) for t, L, R in terms]
    left0 = pi_terms(segC[0]); right0 = [(one, [], [])]
    for j, lab in enumerate(ins['C']):
        right0 = compose(v_terms(lab), right0); right0 = compose(pi_terms(segC[j+1]), right0)
    xo = [(compose(vt_terms(hx), left0) if hx is not None else left0, None, None)]
    if hx is not None: xo += [(scal(p - 2, left0), hx, None), (scal(p - 2, left0), None, hx)]
    yo = [(compose(vt_terms(hy), right0) if hy is not None else right0, None, None)]
    if hy is not None: yo += [(scal(p - 2, right0), hy, None), (scal(p - 2, right0), None, hy)]
    return xo, yo
def fast_p1p1_tau(G, g, pts):
    p = G.p; B = len(pts); T = getT(p)
    ins, segA, segB, segC = build(g); MAP = family_map(segA + segB + segC); mom = kin(pts, MAP)
    hx = ins['x'][0] if ins['x'] else None; hy = ins['y'][0] if ins['y'] else None
    rowsB = {'p': None}; colsB = {'p': None}; rowsA = {'p': None}; colsA = {'p': None}
    if hx is not None: rowsB['H'] = hx; colsA['H'] = hx
    if hy is not None: colsB['H'] = hy; rowsA['H'] = hy
    EB = {k: T.tau(v) for k, v in line_eff2(G, mom, segB, ins['B'], rowsB, colsB).items()}
    EA = {k: T.tau(v) for k, v in line_eff2(G, mom, segA, ins['A'], rowsA, colsA).items()}
    xo, yo = _terms(G, mom, ins, segC, hx, hy, B)
    lab = lambda h: 'p' if h is None else 'H'
    val = np.zeros(B, dtype=np.int64)
    for L, gLx, gRx in xo:
        for R, gLy, gRy in yo:
            # P1P1: S_B[alpha_B, beta_B] with alpha_B = gR(x), beta_B = gL(y); S_A[alpha_A, beta_A] with alpha_A = gR(y), beta_A = gL(x)
            v = T.core(EA[(lab(gRy), lab(gLx))], EB[(lab(gRx), lab(gLy))], L, R)
            val = np.mod(val + v.astype(np.int64), p)
    return val
# ---- [P1P2] in tau-space
def _gl(T, G, t, glab, r):      # tau(gam^r M), gam = Gamma (glab None) or (H Gamma)
    if glab is None: return T.lg(t, r)
    Hm = G.H[glab]; acc = 0
    for a in range(DIM):
        if Hm[r, a]: acc = acc + np.mod(int(Hm[r, a]) % T.p*T.lg(t, a), T.p)
    return np.mod(acc, T.p) if not isinstance(acc, int) else np.zeros_like(t)
def _gr(T, G, t, glab, s):      # tau(M gam^s)
    if glab is None: return T.rg(t, s)
    Hm = G.H[glab]; acc = 0
    for a in range(DIM):
        if Hm[s, a]: acc = acc + np.mod(int(Hm[s, a]) % T.p*T.rg(t, a), T.p)
    return np.mod(acc, T.p) if not isinstance(acc, int) else np.zeros_like(t)
def _wl(T, G, t, w, glab):      # tau((sum_r w_r gam^r) M), w (B, 11)
    acc = 0
    for r in range(DIM): acc = acc + np.mod(_gl(T, G, t, glab, r)*w[:, r:r+1], T.p)
    return np.mod(acc, T.p)
def _wr(T, G, t, w, glab):      # tau(M sum_s w_s gam^s)
    acc = 0
    for s_ in range(DIM): acc = acc + np.mod(_gr(T, G, t, glab, s_)*w[:, s_:s_+1], T.p)
    return np.mod(acc, T.p)
def _tauI(T, B): return np.ascontiguousarray(np.broadcast_to(T.tau(np.eye(32)[None])[0], (B, 1024)))
def index_sum_tau(T, G, h1, g1, h2, g2, mode, left, right):
    p = T.p
    if mode == 'xy':
        # sum_{r,s} core(SA = g2^r h2_s, SB = h1_r g1^s)
        if h1[0] == 's' and h2[0] == 's':
            B = h1[1].shape[0]; I = _tauI(T, B)
            return T.core(_wl(T, G, I, h1[1], g2), _wr(T, G, I, h2[1], g1), left, right)
        if h1[0] == 's':
            t2 = T.tau(h2[1]); B = t2.shape[0]; I = _tauI(T, B)
            SA = np.stack([_wl(T, G, t2[:, s_], h1[1], g2) for s_ in range(DIM)])
            SB = np.stack([_gr(T, G, I, g1, s_) for s_ in range(DIM)])
            return np.mod(T.core(SA, SB, left, right).sum(axis=0), p)
        if h2[0] == 's':
            t1 = T.tau(h1[1]); B = t1.shape[0]; I = _tauI(T, B)
            SA = np.stack([_gl(T, G, I, g2, r_) for r_ in range(DIM)])
            SB = np.stack([_wr(T, G, t1[:, r_], h2[1], g1) for r_ in range(DIM)])
            return np.mod(T.core(SA, SB, left, right).sum(axis=0), p)
        t1 = T.tau(h1[1]); t2 = T.tau(h2[1])
        SA = np.stack([_gl(T, G, t2[:, s_], g2, r_) for r_ in range(DIM) for s_ in range(DIM)])
        SB = np.stack([_gr(T, G, t1[:, r_], g1, s_) for r_ in range(DIM) for s_ in range(DIM)])
        return np.mod(T.core(SA, SB, left, right).sum(axis=0), p)
    else:
        # sum_{m,n} core(SA = h2_m g2^n, SB = g1^m h1_n)
        if h1[0] == 's' and h2[0] == 's':
            B = h1[1].shape[0]; I = _tauI(T, B)
            return T.core(_wr(T, G, I, h2[1], g2), _wl(T, G, I, h1[1], g1), left, right)
        if h1[0] == 's':
            t2 = T.tau(h2[1]); B = t2.shape[0]; I = _tauI(T, B)
            SA = np.stack([_wr(T, G, t2[:, m_], h1[1], g2) for m_ in range(DIM)])
            SB = np.stack([_gl(T, G, I, g1, m_) for m_ in range(DIM)])
            return np.mod(T.core(SA, SB, left, right).sum(axis=0), p)
        if h2[0] == 's':
            t1 = T.tau(h1[1]); B = t1.shape[0]; I = _tauI(T, B)
            SA = np.stack([_gr(T, G, I, g2, n_) for n_ in range(DIM)])
            SB = np.stack([_wl(T, G, t1[:, n_], h2[1], g1) for n_ in range(DIM)])
            return np.mod(T.core(SA, SB, left, right).sum(axis=0), p)
        t1 = T.tau(h1[1]); t2 = T.tau(h2[1])
        SA = np.stack([_gr(T, G, t2[:, m_], g2, n_) for m_ in range(DIM) for n_ in range(DIM)])
        SB = np.stack([_gl(T, G, t1[:, n_], g1, m_) for m_ in range(DIM) for n_ in range(DIM)])
        return np.mod(T.core(SA, SB, left, right).sum(axis=0), p)
# ---------------------------------------------------------------- v2: factor pre-application (INSTR-D-0006 speed-up)
# core = sum_{t,u} c_t c_u tr[F4(R_t SB L_u) R_u SA L_t].  In mode 'xy' (SA = g2^r h2_s, SB = h1_r g1^s) the x-side factors
# commute with the index gammas: R_t SB = (R_t h1_r) g1^s and SA L_t = g2^r (h2_s L_t), so they are applied to the 11
# base vectors before the 121-fold index expansion; the y-side factors L_u, R_u are applied to the expanded stacks.
# In mode 'yx' (SA = h2_m g2^n, SB = g1^m h1_n) the roles are exchanged: SB L_u = g1^m (h1_n L_u), R_u SA = (R_u h2_m) g2^n.
def _gl_all(T, G, t, glab, r):
    return _gl(T, G, t, glab, r)
def _stacks(T, G, h1, g1, h2, g2, mode, preA, preB, B):
    """returns (SA, SB) stacks (n, B, 1024) with preA / preB factors applied to the base vectors"""
    p = T.p
    if mode == 'xy': fA = lambda t: T.apply_right(t, preA); fB = lambda t: T.apply_left(t, preB)
    else:            fA = lambda t: T.apply_left(t, preA);  fB = lambda t: T.apply_right(t, preB)
    I = _tauI(T, B)
    def base(h, f):    # (11, B, 1024) tau vectors of h_r with pre-factors, or None for scalar lines
        if h[0] == 's': return None
        return f(np.ascontiguousarray(np.moveaxis(T.tau(h[1]), 1, 0)))
    tA = base(h2, fA); tB = base(h1, fB)
    IA = fA(I) if tA is None or tB is None else None; IB = fB(I) if tA is None or tB is None else None
    if mode == 'xy':
        # SA = g2^r h2_s, SB = h1_r g1^s
        if tA is None and tB is None: return _wl(T, G, IA, h1[1], g2)[None], _wr(T, G, IB, h2[1], g1)[None]
        if tB is None:   # h1 scalar: SA_s = sum_r w1_r g2^r (h2_s ..), SB_s = (..) g1^s
            SA = np.stack([_wl(T, G, tA[s_], h1[1], g2) for s_ in range(DIM)]); SB = np.stack([_gr(T, G, IB, g1, s_) for s_ in range(DIM)])
            return SA, SB
        if tA is None:   # h2 scalar: SA_r = g2^r (..), SB_r = sum_s w2_s (h1_r ..) g1^s
            SA = np.stack([_gl(T, G, IA, g2, r_) for r_ in range(DIM)]); SB = np.stack([_wr(T, G, tB[r_], h2[1], g1) for r_ in range(DIM)])
            return SA, SB
        SA = np.stack([_gl(T, G, tA, g2, r_) for r_ in range(DIM)]).reshape(DIM*DIM, B, 1024)       # index (r, s)
        SB = np.stack([_gr(T, G, tB, g1, s_) for s_ in range(DIM)]).transpose(1, 0, 2, 3).reshape(DIM*DIM, B, 1024)   # (r, s)
        return SA, SB
    else:
        # SA = h2_m g2^n, SB = g1^m h1_n
        if tA is None and tB is None: return _wr(T, G, IA, h2[1], g2)[None], _wl(T, G, IB, h1[1], g1)[None]
        if tB is None:   # h1 scalar: SA_m = sum_n w1_n (.. h2_m) g2^n, SB_m = g1^m (..)
            SA = np.stack([_wr(T, G, tA[m_], h1[1], g2) for m_ in range(DIM)]); SB = np.stack([_gl(T, G, IB, g1, m_) for m_ in range(DIM)])
            return SA, SB
        if tA is None:   # h2 scalar: SA_n = (..) g2^n, SB_n = sum_m w2_m g1^m (h1_n ..)
            SA = np.stack([_gr(T, G, IA, g2, n_) for n_ in range(DIM)]); SB = np.stack([_wl(T, G, tB[n_], h2[1], g1) for n_ in range(DIM)])
            return SA, SB
        SA = np.stack([_gr(T, G, tA, g2, n_) for n_ in range(DIM)]).transpose(1, 0, 2, 3).reshape(DIM*DIM, B, 1024)   # (m, n)
        SB = np.stack([_gl(T, G, tB, g1, m_) for m_ in range(DIM)]).reshape(DIM*DIM, B, 1024)    # (m, n)
        return SA, SB
def _wsum(T, Z, W):
    Z = np.ascontiguousarray(Z, dtype=np.int64); W = np.ascontiguousarray(W, dtype=np.int64)
    s = np.empty(Z.size//1024, dtype=np.int64)
    T.lib.wdot(_ptr(Z), _ptr(W), ctypes.c_int64(Z.size//1024), _ptr(T.omi), ctypes.c_int64(T.p), _ptr(s))
    return np.mod(s.reshape(Z.shape[:-1]).sum(axis=0), T.p)
def index_sum_tau2(T, G, h1, g1, h2, g2, mode, left, right):
    p = T.p; B = (h1[1] if h1[0] == 's' else h1[1]).shape[0]; val = np.zeros(B, dtype=np.int64)
    if mode == 'xy':
        for ct, Lt, Rt in left:
            SA, SB = _stacks(T, G, h1, g1, h2, g2, mode, Lt, Rt, B)
            for cu, Lu, Ru in right:
                s = _wsum(T, T.apply_right(SB, Lu), T.apply_left(SA, Ru))
                val = np.mod(val + np.mod(np.mod(ct*cu, p)*s, p), p)
    else:
        for cu, Lu, Ru in right:
            SA, SB = _stacks(T, G, h1, g1, h2, g2, mode, Ru, Lu, B)
            for ct, Lt, Rt in left:
                s = _wsum(T, T.apply_left(SB, Rt), T.apply_right(SA, Lt))
                val = np.mod(val + np.mod(np.mod(ct*cu, p)*s, p), p)
    return val

def index_sum_auto(T, G, h1, g1, h2, g2, mode, left, right):
    nb = len(left) if mode == 'xy' else len(right)
    return (index_sum_tau2 if nb <= 2 else index_sum_tau)(T, G, h1, g1, h2, g2, mode, left, right)
def fast_p1p2_tau(G, g, pts, ISUM=None):
    p = G.p; B = len(pts); T = getT(p)
    ins, segA, segB, segC = build(g); MAP = family_map(segA + segB + segC); mom = kin(pts, MAP)
    hx = ins['x'][0] if ins['x'] else None; hy = ins['y'][0] if ins['y'] else None
    xo, yo = _terms(G, mom, ins, segC, hx, hy, B)
    cache = {}
    def HR(segs, labs, glab, key):
        if key not in cache: cache[key] = half_row(G, mom, segs, labs, glab)
        return cache[key]
    def HC(segs, labs, glab, key):
        if key not in cache: cache[key] = half_col(G, mom, segs, labs, glab)
        return cache[key]
    val = np.zeros(B, dtype=np.int64); isum = ISUM or index_sum_tau
    for L, gLx, gRx in xo:
        for R, gLy, gRy in yo:
            aB = HR(segB, ins['B'], gRx, ('rB', gRx)); bA = HC(segA, ins['A'], gLx, ('cA', gLx))
            val = np.mod(val + isum(T, G, aB, gLy, bA, gRy, 'xy', L, R).astype(np.int64), p)
            bB = HC(segB, ins['B'], gLy, ('cB', gLy)); aA = HR(segA, ins['A'], gRy, ('rA', gRy))
            val = np.mod(val + isum(T, G, bB, gRx, aA, gLx, 'yx', L, R).astype(np.int64), p)
    return val
if __name__ == '__main__':
    import time
    H, ms = case_H2('gauge1'); G = Grav(1048573, H, ms); rng = np.random.default_rng(17); ok = True
    for g in [('x','y',None), ('A','B',None), ('A','C',None), ('x','A',None), ('C','C',(1,2)), ('A','A',(1,2)), ('C','y',None), ('B','x',None)]:
        pts = rng.integers(-4, 5, (32, 9))
        t0 = time.time(); a1 = fast_p1p1(G, g, pts); b1 = fast_p1p1_tau(G, g, pts); t1 = time.time()
        a2 = fast_p1p2(G, g, pts); t2 = time.time(); b2 = fast_p1p2_tau(G, g, pts); t3 = time.time()
        c2 = fast_p1p2_tau(G, g, pts, ISUM=index_sum_tau)
        e1, e2 = np.array_equal(a1, b1), np.array_equal(a2, b2) and np.array_equal(a2, c2); ok &= e1 and e2
        print(g, 'p1p1 tau == numpy:', e1, ' p1p2 tau == numpy:', e2, ' times p1p2 numpy %.2fs tau %.2fs' % (t2 - t1, t3 - t2), flush=True)
    print('ALL AGREE' if ok else 'MISMATCH')
