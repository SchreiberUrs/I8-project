"""
Track D, INSTR-D-0006 (copy of d5_core.py; kin() also accepts 10-column Gram-realisation points). Two-loop O(g^2) gravitino-Pauli/three-form sector of the Gamma.psi-gauge CJS action.
Gravitino line: strict 11D vector-spinor (352 = 11 x 32), D2 propagator numerator S9 (xi = -9/4) and D2 RS-graviton
vertex 32 V(q, k, H) (d5_rs.py, copied from work/D2).  C line, graphs, routing, kite family, polarisations: as D4.
Pauli coupling (CJS, checked in d5_pauli_check.py):
   psibar_mu (Gamma^{mu nu rho sigma lambda tau} w + 12 Gamma^{rho sigma} w^{mu nu}_{rho sigma}) psi_nu = 12 psibar_mu (G^mu Y G^nu - G^nu Y G^mu) psi_nu,
   Y = Gamma(w) = sum_{A ordered} w_A Gamma^A.   Weights (a, b):  P = a P1 - b P2,  P1 = G^mu Y G^nu,  P2 = G^nu Y G^mu  (blocks (mu, nu)).
   Each of P1, P2 is separately background covariant (all gamma and form indices curved), so the O(g^2) two-point
   function a^2 S11 - a b S12 + b^2 S22 has each coefficient separately transverse.
Pauli-H vertex (all curved; e^mu_a = delta - H/2, det e = 1 + trH/2), scaled x4:
   4 P_H(w) = P(4 Vt w) - 2 [a((HG)^mu Y G^nu + G^mu Y (HG)^nu) - b((HG)^nu Y G^mu + G^nu Y (HG)^mu)],   Vt = trH/2 - Hder/2,
   (HG)^mu = sum_a H_{mu a} Gamma^a.   Mutation control: Hder -> -Hder in the 4-form part (as D4).
Scales: S9 x9 per gravitino propagator, RS vertex x32, Pi x2, C-insertion x2, Pauli-H x4.
This file provides (i) brute(): direct 352-dim evaluation mod p for any (a, b) (validation, slow), and
(ii) fast_p1p1(): the [P1P1] piece through effective spin-1/2 lines Jt_al S J_be (32 x 32) and the D4 Clifford C-kernel.
"""
import numpy as np, sympy as sp, itertools, json, sys, time, hashlib
src = open('d4_fast.py').read().rsplit("if __name__ == '__main__':", 1)[0]
exec(src)
import d5_rs
from d4_rules import Lam, Pnu, Hder4, F3, F4 as F4list, G4
SD = 32*DIM
def mmod(X, p, ip):
    R, I_ = to_int(X); return np.mod(R + ip*I_, p).astype(np.float64)
class Grav:
    """per-prime constants for the gravitino sector"""
    def __init__(self, p, H, msign):
        self.F = Fast(p, H, msign); self.p = p; ip = self.F.ip; self.ip = ip; self.H = H; self.msign = msign
        Gm = self.F.Gm
        self.J = Gm.reshape(DIM*32, 32).copy()                      # 352 x 32: block mu = Gamma^mu
        self.Jt = np.concatenate(list(Gm), axis=1)                    # 32 x 352: block nu = Gamma^nu
        self.S9a = np.array([mmod(d5_rs.S9(e[a]), p, ip) for a in range(DIM)])      # S9(q) = sum_a q_a S9a
        self.HG = {lab: np.mod(np.einsum('ma,aij->mij', H[lab], Gm), p) for lab in H}  # (HG)^mu
        self.JH = {lab: self.HG[lab].reshape(DIM*32, 32).copy() for lab in H}
        self.JtH = {lab: np.concatenate(list(self.HG[lab]), axis=1) for lab in H}
        self.V = {}
        for lab in H:
            kap = INJ_VEC[lab]; z = np.zeros(DIM, dtype=np.int64)
            V0c = d5_rs.vertex(z, kap, H[lab]); V0 = mmod(V0c, p, ip)
            Va = np.array([mmod(d5_rs.vertex(e[a], kap, H[lab]) - V0c, p, ip) for a in range(DIM)])
            self.V[lab] = (V0, Va)
            blk = lambda M: M.reshape(DIM, 32, DIM, 32).transpose(0, 2, 1, 3).reshape(DIM, DIM, 1024)
            Vt = np.concatenate([blk(V0)[None], np.array([blk(Va[a]) for a in range(DIM)])])        # (12, rho, sigma, 1024)
            self.Vt_rs = Vt.reshape(12*DIM*DIM, 1024)                                              # weights (a', rho, sigma)
            self.Vt_r = Vt.transpose(0, 1, 2, 3).reshape(12*DIM, DIM*1024)                         # (a', rho) -> (sigma, 1024)
            self.Vt_s = Vt.transpose(0, 2, 1, 3).reshape(12*DIM, DIM*1024)                         # (a', sigma) -> (rho, 1024)
            if not hasattr(self, 'VT'): self.VT = {}
            self.VT[lab] = (self.Vt_rs, self.Vt_r, self.Vt_s)
    def S9(self, q):            # q: (B, 11) ints -> (B, 352, 352)
        return np.mod(np.einsum('ba,aij->bij', np.mod(q, self.p).astype(np.float64), self.S9a), self.p)
    def Vq(self, lab, q):
        V0, Va = self.V[lab]
        return np.mod(V0[None] + np.einsum('ba,aij->bij', np.mod(q, self.p).astype(np.float64), Va), self.p)
def kin(pts, MAP):
    """pts: (B, 9) integer points (u1,u2,x11,x12,x21,x22,s,t1,t2) as in D4/D5, or (B, 10) Gram-realisation points
    (u1,u2,x11,x12,x21,x22,s,t1,t2,t3) mod p (d6_gram.realize) with l2 spectators in e3, e4, e5"""
    B = len(pts)
    l1 = np.zeros((B, DIM), dtype=np.int64); l2 = np.zeros((B, DIM), dtype=np.int64)
    l1[:, 0], l1[:, 1], l1[:, 2], l1[:, 3] = pts[:, 0], pts[:, 2], pts[:, 3], pts[:, 6]
    l2[:, 0], l2[:, 1], l2[:, 2], l2[:, 3], l2[:, 4] = pts[:, 1], pts[:, 4], pts[:, 5], pts[:, 7], pts[:, 8]
    if pts.shape[1] == 10: l2[:, 5] = pts[:, 9]
    Mm, sh, _ = MAP
    lA = Mm[0, 0]*l1 + Mm[0, 1]*l2 + sh[0]*k; lB = Mm[1, 0]*l1 + Mm[1, 1]*l2 + sh[1]*k
    return lambda v: v[0]*lA + v[1]*lB + v[2]*k
def line_full(G, mom, segs, labels):
    """352 x 352 line operator  S9(q_n) V_{n-1} S9(q_{n-1}) ... V_0 S9(q_0)  (B, 352, 352)"""
    p = G.p; M = G.S9(mom(segs[0]))
    for j, lab in enumerate(labels):
        M = np.mod(np.matmul(G.Vq(lab, mom(segs[j])), M), p)
        M = np.mod(np.matmul(G.S9(mom(segs[j+1])), M), p)
    return M
def rowS9(G, R, q):
    """R S9(q) for a row R (B, 32, 352), structured: blocks (R S9)_s = (RG qs - 2 Rq) G_s + 9 R_s qs - 2 q_s RG,
    RG = sum_r R_r G_r, Rq = sum_r q_r R_r   (S9_{rs} = G_r qs G_s + 9 qs delta_rs - 2 (q_r G_s + G_r q_s))"""
    p = G.p; Gm = G.F.Gm; B = R.shape[0]
    Rb = R.reshape(B, 32, DIM, 32).transpose(0, 2, 1, 3)                              # (B, 11, 32, 32)
    qf = np.mod(q, p).astype(np.float64)
    qs = np.mod(np.einsum('bn,nij->bij', qf, Gm), p)
    RG = np.mod(np.einsum('brij,rjk->bik', Rb, Gm), p)
    Rq = np.mod(np.einsum('br,brij->bij', qf, Rb), p)
    X = np.mod(np.matmul(RG, qs) - 2*Rq, p)
    out = np.mod(np.einsum('bij,sjk->bsik', X, Gm), p) + np.mod(9*np.mod(np.matmul(Rb, qs[:, None]), p), p) \
          - np.mod(2*np.einsum('bs,bij->bsij', qf, RG), p)
    out = np.mod(out, p)
    return out.transpose(0, 2, 1, 3).reshape(B, 32, SD)
def line_eff(G, mom, segs, labels, rows, cols):
    """effective 32x32 lines  r S c  for r in rows (32x352), c in cols (352x32): dict (ri, ci) -> (B,32,32)"""
    p = G.p; out = {}
    B = len(mom(segs[0]))
    for ri, r in rows.items():
        R = rowS9(G, np.broadcast_to(r, (B, 32, SD)), mom(segs[-1]))
        for j in range(len(labels) - 1, -1, -1):
            R = np.mod(np.matmul(R, G.Vq(labels[j], mom(segs[j]))), p)
            R = rowS9(G, R, mom(segs[j]))
        for ci, c in cols.items(): out[(ri, ci)] = np.mod(np.matmul(R, c), p)
    return out
def line_eff2(G, mom, segs, labels, rows, cols):
    """same as line_eff, by analytic contraction (rows/cols in {'p', 'H'} with the H matrix given):
    rows: dict name -> None (plain Jt) or H-matrix label;  cols likewise.  Uses
      Jt S9(q) J = -4 qs;  Jt S9(q) = -4 q (scalar row);  S9(q) J = -4 q (scalar column);
      (Jt_H S9(q))_s = A G_s + 9 (HG)_s qs - 2 trH q_s,  A = trH qs - 2 (Hq)slash;
      (S9(q) J_H)_s  = G_s A' + 9 qs (HG)_s - 2 trH q_s,  A' = trH qs - 2 (Hq)slash."""
    p = G.p; Gm = G.F.Gm; out = {}
    qs_ = lambda q: np.mod(np.einsum('bn,nij->bij', np.mod(q, p).astype(np.float64), Gm), p)
    B = len(mom(segs[0])); f = lambda q: np.mod(q, p).astype(np.float64)
    def Hrow(lab, q):          # (Jt_H S9(q))_s  -> (B, 11, 32, 32)
        Hm = G.H[lab]; trH = int(np.trace(Hm)); qf = f(q); qsl = qs_(q)
        A = np.mod(trH*qsl - 2*qs_(q @ Hm.T), p)
        return np.mod(np.mod(np.einsum('bij,sjk->bsik', A, Gm), p) + np.mod(9*np.einsum('sij,bjk->bsik', G.HG[lab], qsl), p)
                      - np.mod(2*trH*np.einsum('bs,ij->bsij', qf, np.eye(32)), p), p)
    def Hcol(lab, q):          # (S9(q) J_H)_s
        Hm = G.H[lab]; trH = int(np.trace(Hm)); qf = f(q); qsl = qs_(q)
        A = np.mod(trH*qsl - 2*qs_(q @ Hm.T), p)
        return np.mod(np.mod(np.einsum('sij,bjk->bsik', Gm, A), p) + np.mod(9*np.einsum('bij,sjk->bsik', qsl, G.HG[lab]), p)
                      - np.mod(2*trH*np.einsum('bs,ij->bsij', qf, np.eye(32)), p), p)
    def qq(q): return np.concatenate([np.ones((len(q), 1)), f(q)], axis=1)          # (B, 12)
    def V_rc(lab, q, r, c):    # sum r_rho c_sigma V^{rho sigma}(q), r, c scalar vectors (B, 11)
        W = np.mod(np.einsum('ba,br->bar', qq(q), r), p)
        W = np.mod(np.einsum('bar,bs->bars', W, c), p).reshape(B, -1)
        return np.mod(W @ G.VT[lab][0], p).reshape(B, 32, 32)
    def V_r(lab, q, r):        # (r V)_sigma, r scalar (B, 11) -> (B, 11, 32, 32)
        W = np.mod(np.einsum('ba,br->bar', qq(q), r), p).reshape(B, -1)
        return np.mod(W @ G.VT[lab][1], p).reshape(B, DIM, 32, 32)
    def V_c(lab, q, c):        # (V c)_rho
        W = np.mod(np.einsum('ba,bs->bas', qq(q), c), p).reshape(B, -1)
        return np.mod(W @ G.VT[lab][2], p).reshape(B, DIM, 32, 32)
    def dot(Rv, Cv):           # sum_s R_s C_s, (B,11,32,32) x (B,11,32,32)
        return np.mod(np.sum(np.mod(np.matmul(Rv, Cv), p), axis=1), p)
    def dots(Rv, c): return np.mod(np.einsum('bsij,bs->bij', Rv, c), p)              # sum_s R_s c_s (scalar c)
    n = len(labels)
    for ri, rlab in rows.items():
        for ci, clab in cols.items():
            qL, q0 = mom(segs[-1]), mom(segs[0])
            if n == 0:
                q = qL; qsl = qs_(q)
                if rlab is None and clab is None: val = np.mod(-4*qsl, p)
                elif rlab is None: val = np.mod(-4*np.einsum('bs,bsij->bij', f(q), np.broadcast_to(G.HG[clab], (B, DIM, 32, 32))), p)
                elif clab is None: val = np.mod(-4*np.einsum('bs,bsij->bij', f(q), np.broadcast_to(G.HG[rlab], (B, DIM, 32, 32))), p)
                else: val = np.mod(np.sum(np.mod(np.matmul(Hrow(rlab, q), np.broadcast_to(G.HG[clab], (B, DIM, 32, 32))), p), axis=1), p)
            elif n == 1:
                lab = labels[0]
                r = None if rlab is not None else np.mod(-4*f(qL), p)
                c = None if clab is not None else np.mod(-4*f(q0), p)
                if r is not None and c is not None: val = V_rc(lab, q0, r, c)
                elif r is not None: val = dot(V_r(lab, q0, r), Hcol(clab, q0))
                elif c is not None: val = dot(Hrow(rlab, qL), V_c(lab, q0, c))
                else: raise NotImplementedError('H on both ends of a line with an insertion')
            elif n == 2:
                assert rlab is None and clab is None
                q2, q1 = qL, mom(segs[1])
                u = V_r(labels[1], q1, np.mod(-4*f(q2), p))          # (r V1)_tau   (V1 = labels[1] at incoming q1)
                w = V_c(labels[0], q0, np.mod(-4*f(q0), p))          # (V0 c)_kappa
                qsl = qs_(q1); qf = f(q1)
                uG = np.mod(np.einsum('btij,tjk->bik', u, Gm), p); Gw = np.mod(np.einsum('tij,btjk->bik', Gm, w), p)
                val = np.mod(np.matmul(np.mod(np.matmul(uG, qsl), p), Gw) + 9*np.mod(np.sum(np.mod(np.matmul(np.mod(np.matmul(u, qsl[:, None]), p), w), p), axis=1), p)
                             - 2*np.mod(np.matmul(dots(u, qf), Gw), p) - 2*np.mod(np.matmul(uG, dots(w, qf)), p), p)
            else: raise NotImplementedError
            out[(ri, ci)] = val
    return out
# ------------------------------------------------------------------ brute force (validation)
def Pmat(G, M, a, b):
    """(B,32,32) 4-form element M -> (B,352,352) with blocks a G^mu M G^nu - b G^nu M G^mu"""
    p = G.p; Gm = G.F.Gm; B = len(M)
    L = np.mod(np.einsum('mij,bjk->bmik', Gm, M), p)                    # G^mu M   (B,11,32,32)
    T1 = np.mod(np.einsum('bmik,nkl->bminl', L, Gm), p)                 # G^mu M G^nu  (B, mu, i, nu, l)
    out = (a*T1 - b*T1.transpose(0, 3, 2, 1, 4)).reshape(B, SD, SD)
    return np.mod(out, p)
def PHextra(G, M, lab, a, b):
    """-2 [a((HG)^mu M G^nu + G^mu M (HG)^nu) - b((HG)^nu M G^mu + G^nu M (HG)^mu)]"""
    p = G.p; Gm = G.F.Gm; HG = G.HG[lab]; B = len(M)
    L1 = np.mod(np.einsum('mij,bjk->bmik', HG, M), p); L2 = np.mod(np.einsum('mij,bjk->bmik', Gm, M), p)
    T = np.mod(np.einsum('bmik,nkl->bminl', L1, Gm), p) + np.mod(np.einsum('bmik,nkl->bminl', L2, HG), p)
    out = (a*T - b*T.transpose(0, 3, 2, 1, 4)).reshape(B, SD, SD)
    return np.mod(-2*out, p)
def brute(G, g, pts, a=1, b=1, ay=None, by=None):
    """direct evaluation mod p at points (B small); equals the fast (stored) numerator / 2^(1 + nC) (C-line Pi used unscaled here)"""
    p = G.p; F = G.F
    ins, segA, segB, segC = build(g); MAP = family_map(segA + segB + segC); mom = kin(pts, MAP); B = len(pts)
    SA = line_full(G, mom, segA, ins['A']); SB = line_full(G, mom, segB, ins['B'])
    nc = len(F3)
    def pauli(pv, labels):
        pv = np.mod(pv, p).astype(np.float64)
        Mpl = np.mod(np.einsum('bn,nk->bk', pv, F.Lam2), p).reshape(B, nc, 32, 32)          # Gamma(p ^ e_c)
        if not labels:
            return [Pmat(G, Mpl[:, c], a, b) for c in range(nc)]
        lab = labels[0]
        M2 = np.mod(np.einsum('bn,nk->bk', pv, F.LamH[lab]), p).reshape(B, nc, 32, 32)       # Gamma(2 Vt (p ^ e_c)) (msign)
        return [np.mod(Pmat(G, np.mod(2*M2[:, c], p), a, b) + PHextra(G, Mpl[:, c], lab, a, b), p) for c in range(nc)]
    ax_, bx_ = a, b; ay_, by_ = (a if ay is None else ay), (b if by is None else by)
    def pauli_w(pv, labels, a, b):
        pv = np.mod(pv, p).astype(np.float64)
        Mpl = np.mod(np.einsum('bn,nk->bk', pv, F.Lam2), p).reshape(B, nc, 32, 32)
        if not labels: return [Pmat(G, Mpl[:, c], a, b) for c in range(nc)]
        lab = labels[0]
        M2 = np.mod(np.einsum('bn,nk->bk', pv, F.LamH[lab]), p).reshape(B, nc, 32, 32)
        return [np.mod(Pmat(G, np.mod(2*M2[:, c], p), a, b) + PHextra(G, Mpl[:, c], lab, a, b), p) for c in range(nc)]
    Px = pauli_w(mom(segC[0]), ins['x'], ax_, bx_); Py = pauli_w(mom(segC[-1]), ins['y'], ay_, by_)
    T = np.array([np.mod(np.matmul(Px[c], SB), p) for c in range(nc)])                     # (nc, B, 352, 352)
    U = np.array([np.mod(np.matmul(Py[c], SA), p) for c in range(nc)])
    if not ins['C']:
        val = np.zeros(B, dtype=np.int64)
        for c in range(nc):
            val = np.mod(val + np.sum(np.mod(T[c]*U[c].transpose(0, 2, 1), p), axis=(1, 2)).astype(np.int64), p)   # reduce products before summing (< 2^53)
        return val
    Tm = T.transpose(1, 0, 2, 3).reshape(B, nc, SD*SD); Um = U.transpose(1, 0, 3, 2).reshape(B, nc, SD*SD)
    Z = np.zeros((B, nc, nc))
    for bb in range(B):
        for i0 in range(0, SD*SD, 4096):                                              # chunk sums < 2^53
            Z[bb] = np.mod(Z[bb] + np.mod(Tm[bb][:, i0:i0+4096] @ Um[bb][:, i0:i0+4096].T, p), p)
    def Pm(pv): return np.mod(np.einsum('bn,nAc->bAc', np.mod(pv, p).astype(np.float64), F.Pnu2.reshape(DIM, -1, nc)), p)
    Wt = None
    for j, lab in enumerate(ins['C']):
        Pa, Pb = Pm(mom(segC[j])), Pm(mom(segC[j+1]))
        Vc = np.mod(np.trace(F.H[lab])*np.eye(len(F4list)) - 2*Hder4(F.H[lab]), p)
        W = np.mod(np.matmul(Pa.transpose(0, 2, 1), np.mod(np.matmul(Vc[None], Pb), p)), p)
        Wt = W if Wt is None else np.mod(np.matmul(Wt, W), p)
    return np.mod(np.sum(np.mod(Wt.astype(np.int64)*Z.astype(np.int64), p), axis=(1, 2)), p).astype(np.int64)
# ------------------------------------------------------------------ fast [P1P1]
def core(F, SA, SB, left, right):
    """D4 Clifford C-kernel: sum_{t,u} c_t c_u tr[F4(R_t S_B L_u) R_u S_A L_t]"""
    p = F.p; B = SA.shape[0]; red = lambda X: np.mod(X, p)
    I = np.broadcast_to(np.eye(32), (B, 32, 32))
    def stack(M): return I if M is None else M
    nt, nu = len(left), len(right)
    X = np.stack([red(np.matmul(stack(Rt), SB)) for ct, Lt, Rt in left])
    Y = np.stack([red(np.matmul(stack(Ru), SA)) for cu, Lu, Ru in right])
    Lu = np.stack([np.broadcast_to(stack(Lu_), (B, 32, 32)) for cu, Lu_, Ru in right])
    Lt = np.stack([np.broadcast_to(stack(Lt_), (B, 32, 32)) for ct, Lt_, Rt in left])
    ct = np.stack([c for c, _, _ in left]); cu = np.stack([c for c, _, _ in right])
    val = np.zeros(B, dtype=np.int64)
    for t in range(nt):
        Z = red(np.matmul(X[t][None], Lu)); W = red(np.matmul(Y, Lt[t][None]))
        FZ = red(Z.reshape(nu*B, 1024) @ F.F4T).reshape(nu, B, 1024)
        tr = np.mod(np.einsum('ubk,ubk->ub', FZ, W.transpose(0, 1, 3, 2).reshape(nu, B, 1024)), p).astype(np.int64)
        cc = np.mod(ct[t][None]*cu, p)
        val = np.mod(val + np.sum(np.mod(cc*tr, p), axis=0), p)
    return val
def fast_p1p1(G, g, pts):
    p = G.p; F = G.F; B = len(pts); red = lambda X: np.mod(X, p)
    ins, segA, segB, segC = build(g); MAP = family_map(segA + segB + segC); mom = kin(pts, MAP)
    hx = ins['x'][0] if ins['x'] else None; hy = ins['y'][0] if ins['y'] else None
    # effective lines: S_B[alpha, beta] = Jt_alpha S_B J_beta, alpha in {p, Hx}, beta in {p, Hy};  S_A: alpha in {p, Hy}, beta in {p, Hx}
    rowsB = {'p': None}; colsB = {'p': None}; rowsA = {'p': None}; colsA = {'p': None}
    if hx is not None: rowsB['H'] = hx; colsA['H'] = hx
    if hy is not None: colsB['H'] = hy; rowsA['H'] = hy
    EB = line_eff2(G, mom, segB, ins['B'], rowsB, colsB); EA = line_eff2(G, mom, segA, ins['A'], rowsA, colsA)
    one = np.ones(B, dtype=np.int64)
    def sl(q): return red(np.einsum('bn,nij->bij', np.mod(q, p).astype(np.float64), F.Gm))
    def pi_terms(q):
        q = mom(q); q2 = np.mod(np.einsum('bn,bn->b', q, q), p).astype(np.int64); qs = sl(q)
        return [(q2, None, None), ((p - 1)*one, qs, qs)]
    def v_terms(lab): return [(np.mod(c, p)*one, F.Gm[a], F.Gm[b_]) for c, a, b_ in F.Hterms[lab]]
    def vt_terms(lab):
        tr = int(np.trace(F.H[lab])); c0, s = (1, 1) if F.msign == 1 else (3, -1)
        return [(np.mod(c0*tr, p)*one, None, None)] + [(np.mod(s*c, p)*one, F.Gm[a], F.Gm[b_]) for c, a, b_ in F.Hterms[lab]]
    def mul(X, Y):
        if X is None: return Y
        if Y is None: return X
        return red(np.matmul(X, Y))
    def compose(outer, inner):
        return [(np.mod(cu*ct, p), mul(Lu, Lt), mul(Rt, Ru)) for cu, Lu, Ru in outer for ct, Lt, Rt in inner]
    def scal(c, terms): return [(np.mod(c*t, p), L, R) for t, L, R in terms]
    left0 = pi_terms(segC[0])
    right0 = [(one, None, None)]
    for j, lab in enumerate(ins['C']):
        right0 = compose(v_terms(lab), right0); right0 = compose(pi_terms(segC[j+1]), right0)
    # x options: (left terms, beta_A, alpha_B); y options: (right terms, beta_B, alpha_A)
    xo = [(compose(vt_terms(hx), left0) if hx is not None else left0, 'p', 'p')]
    if hx is not None: xo += [(scal(p - 2, left0), 'H', 'p'), (scal(p - 2, left0), 'p', 'H')]
    yo = [(compose(vt_terms(hy), right0) if hy is not None else right0, 'p', 'p')]
    if hy is not None: yo += [(scal(p - 2, right0), 'H', 'p'), (scal(p - 2, right0), 'p', 'H')]
    val = np.zeros(B, dtype=np.int64)
    for L, bA, aB in xo:
        for R, bB, aA in yo:
            val = np.mod(val + core(F, EA[(aA, bA)], EB[(aB, bB)], L, R), p)
    return val
def scale_of_grav(ins):
    nA, nB, nC = len(ins['A']), len(ins['B']), len(ins['C']); nv = len(ins['x']) + len(ins['y'])
    return 9**(2 + nA + nB) * 32**(nA + nB) * 2**(1 + nC) * 2**nC * 4**nv
# ------------------------------------------------------------------ fast [P1P2] = tr[P1_x S_B P2_y S_A] + tr[P2_x S_B P1_y S_A]
# P1 block (mu,nu) = gL^mu Y gR^nu ;  P2 block (mu,nu) = gL^nu Y gR^mu   (gL, gR in {G, HG})
#  (P1_x, P2_y):  sum_{rho,sig} tr[ Y (aB_rho g'L^sig) Y' (g'R^rho bA_sig) ],  aB = Jt_{gR(x)} S_B (free column), bA = S_A J_{gL(x)} (free row)
#  (P2_x, P1_y):  sum_{mu,nu}  tr[ Y (gR^mu bB_nu) Y' (aA_mu gL^nu) ],         bB = S_B J_{g'L(y)},  aA = Jt_{g'R(y)} S_A
# half-lines are ('s', (B,11) scalar coefficients of the 32x32 unit) or ('g', (B,11,32,32)).
def _qs(G, q): return np.mod(np.einsum('bn,nij->bij', np.mod(q, G.p).astype(np.float64), G.F.Gm), G.p)
def _Vdense(G, lab, q):
    V0, Va = G.V[lab]
    if not hasattr(G, 'Vstack'): G.Vstack = {}
    if lab not in G.Vstack: G.Vstack[lab] = np.concatenate([V0.reshape(1, -1), Va.reshape(DIM, -1)])     # (12, 352^2)
    qq = np.concatenate([np.ones((len(q), 1)), np.mod(q, G.p).astype(np.float64)], axis=1)
    return np.mod(qq @ G.Vstack[lab], G.p).reshape(len(q), SD, SD)
def _rowS9(G, u, q):       # (u S9(q))_r for row-type u (B,11,32,32)
    p = G.p; Gm = G.F.Gm; qf = np.mod(q, p).astype(np.float64); qsl = _qs(G, q)
    uG = np.mod(np.einsum('btij,tjk->bik', u, Gm), p); uq = np.mod(np.einsum('bt,btij->bij', qf, u), p)
    X = np.mod(np.matmul(uG, qsl) - 2*uq, p)
    return np.mod(np.mod(np.einsum('bij,rjk->brik', X, Gm), p) + np.mod(9*np.mod(np.matmul(u, qsl[:, None]), p), p)
                  - np.mod(2*np.einsum('br,bij->brij', qf, uG), p), p)
def _S9col(G, w, q):       # (S9(q) w)_s for column-type w
    p = G.p; Gm = G.F.Gm; qf = np.mod(q, p).astype(np.float64); qsl = _qs(G, q)
    Gw = np.mod(np.einsum('tij,btjk->bik', Gm, w), p); qw = np.mod(np.einsum('bt,btij->bij', qf, w), p)
    X = np.mod(np.matmul(qsl, Gw) - 2*qw, p)
    return np.mod(np.mod(np.einsum('sij,bjk->bsik', Gm, X), p) + np.mod(9*np.mod(np.matmul(qsl[:, None], w), p), p)
                  - np.mod(2*np.einsum('bs,bij->bsij', qf, Gw), p), p)
def _gen(h, B):
    kind, v = h
    if kind == 'g': return v
    return np.mod(np.einsum('bs,ij->bsij', v, np.eye(32)), _P_[0])
_P_ = [0]
def _rowV(G, h, lab, q):   # row half-line times V(q)
    p = G.p; B = len(q)
    if h[0] == 's':
        qq = np.concatenate([np.ones((B, 1)), np.mod(q, p).astype(np.float64)], axis=1)
        W = np.mod(np.einsum('ba,br->bar', qq, h[1]), p).reshape(B, -1)
        return np.mod(W @ G.VT[lab][1], p).reshape(B, DIM, 32, 32)
    u = h[1]; R = u.transpose(0, 2, 1, 3).reshape(B, 32, SD)
    R = np.mod(np.matmul(R, _Vdense(G, lab, q)), p)
    return R.reshape(B, 32, DIM, 32).transpose(0, 2, 1, 3)
def _Vcol(G, h, lab, q):   # V(q) times column half-line
    p = G.p; B = len(q)
    if h[0] == 's':
        qq = np.concatenate([np.ones((B, 1)), np.mod(q, p).astype(np.float64)], axis=1)
        W = np.mod(np.einsum('ba,bs->bas', qq, h[1]), p).reshape(B, -1)
        return np.mod(W @ G.VT[lab][2], p).reshape(B, DIM, 32, 32)
    w = h[1]; C = w.reshape(B, SD, 32)
    C = np.mod(np.matmul(_Vdense(G, lab, q), C), p)
    return C.reshape(B, DIM, 32, 32)
def half_row(G, mom, segs, labels, glab):
    """(Jt_g S)_rho for the line S = S9(q_n) V ... V S9(q_0); glab None (g = Gamma) or an H label"""
    p = G.p; _P_[0] = p
    qL = mom(segs[-1]); qf = np.mod(qL, p).astype(np.float64)
    if glab is None: h = ('s', np.mod(-4*qf, p))
    else:
        Hm = G.H[glab]; trH = int(np.trace(Hm)); qsl = _qs(G, qL); A = np.mod(trH*qsl - 2*_qs(G, qL @ Hm.T), p); B = len(qL)
        h = ('g', np.mod(np.mod(np.einsum('bij,sjk->bsik', A, G.F.Gm), p) + np.mod(9*np.einsum('sij,bjk->bsik', G.HG[glab], qsl), p)
                         - np.mod(2*trH*np.einsum('bs,ij->bsij', qf, np.eye(32)), p), p))
    for j in range(len(labels) - 1, -1, -1):
        u = _rowV(G, h, labels[j], mom(segs[j])); h = ('g', _rowS9(G, u, mom(segs[j])))
    return h
def half_col(G, mom, segs, labels, glab):
    """(S J_g)_sigma"""
    p = G.p; _P_[0] = p
    q0 = mom(segs[0]); qf = np.mod(q0, p).astype(np.float64)
    if glab is None: h = ('s', np.mod(-4*qf, p))
    else:
        Hm = G.H[glab]; trH = int(np.trace(Hm)); qsl = _qs(G, q0); A = np.mod(trH*qsl - 2*_qs(G, q0 @ Hm.T), p)
        h = ('g', np.mod(np.mod(np.einsum('sij,bjk->bsik', G.F.Gm, A), p) + np.mod(9*np.einsum('bij,sjk->bsik', qsl, G.HG[glab]), p)
                         - np.mod(2*trH*np.einsum('bs,ij->bsij', qf, np.eye(32)), p), p))
    for j in range(len(labels)):
        w = _Vcol(G, h, labels[j], mom(segs[j])); h = ('g', _S9col(G, w, mom(segs[j+1])))
    return h
def _gam(G, glab): return G.F.Gm if glab is None else G.HG[glab]
def index_sum(G, h1, gam1, h2, gam2, mode, left, right):
    """mode 'xy': sum_{r,s} core(SA = gam2^r h2_s, SB = h1_r gam1^s)    [ (P1_x,P2_y): h1 = aB, gam1 = g'L(y), gam2 = g'R(y), h2 = bA ]
       mode 'yx': sum_{m,n} core(SA = h2_m gam2^n, SB = gam1^m h1_n)    [ (P2_x,P1_y): h1 = bB, gam1 = gR(x), h2 = aA, gam2 = gL(x) ]"""
    p = G.p; F = G.F; B = None
    def sw(h, gam):            # sum_r h_r gam^r for scalar h
        return np.mod(np.einsum('br,rij->bij', h[1], gam), p)
    if mode == 'xy':
        if h1[0] == 's' and h2[0] == 's': return core(F, np.mod(sw(h1, gam2), p), sw(h2, gam1), left, right)
        if h1[0] == 's':           # sum_s core(SA = (sum_r h1_r gam2^r) h2_s, SB = gam1^s)
            Gs = sw(h1, gam2); Bn = Gs.shape[0]; tot = np.zeros(Bn, dtype=np.int64)
            for s_ in range(DIM): tot = np.mod(tot + core(F, np.mod(np.matmul(Gs, h2[1][:, s_]), p), np.broadcast_to(gam1[s_], (Bn, 32, 32)), left, right), p)
            return tot
        if h2[0] == 's':           # sum_r core(SA = gam2^r, SB = h1_r (sum_s h2_s gam1^s))
            Gt = sw(h2, gam1); Bn = Gt.shape[0]; tot = np.zeros(Bn, dtype=np.int64)
            for r_ in range(DIM): tot = np.mod(tot + core(F, np.broadcast_to(gam2[r_], (Bn, 32, 32)), np.mod(np.matmul(h1[1][:, r_], Gt), p), left, right), p)
            return tot
        Bn = h1[1].shape[0]; tot = np.zeros(Bn, dtype=np.int64)
        for r_ in range(DIM):
            for s_ in range(DIM):
                tot = np.mod(tot + core(F, np.mod(np.matmul(np.broadcast_to(gam2[r_], (Bn, 32, 32)), h2[1][:, s_]), p),
                                        np.mod(np.matmul(h1[1][:, r_], np.broadcast_to(gam1[s_], (Bn, 32, 32))), p), left, right), p)
        return tot
    else:
        if h1[0] == 's' and h2[0] == 's': return core(F, sw(h2, gam2), np.mod(sw(h1, gam1), p), left, right)
        if h1[0] == 's':           # sum_m core(SA = h2_m (sum_n h1_n gam2^n), SB = gam1^m)
            Gn = sw(h1, gam2); Bn = Gn.shape[0]; tot = np.zeros(Bn, dtype=np.int64)
            for m_ in range(DIM): tot = np.mod(tot + core(F, np.mod(np.matmul(h2[1][:, m_], Gn), p), np.broadcast_to(gam1[m_], (Bn, 32, 32)), left, right), p)
            return tot
        if h2[0] == 's':           # sum_n core(SA = gam2^n, SB = (sum_m h2_m gam1^m) h1_n)
            Gm_ = sw(h2, gam1); Bn = Gm_.shape[0]; tot = np.zeros(Bn, dtype=np.int64)
            for n_ in range(DIM): tot = np.mod(tot + core(F, np.broadcast_to(gam2[n_], (Bn, 32, 32)), np.mod(np.matmul(Gm_, h1[1][:, n_]), p), left, right), p)
            return tot
        Bn = h1[1].shape[0]; tot = np.zeros(Bn, dtype=np.int64)
        for m_ in range(DIM):
            for n_ in range(DIM):
                tot = np.mod(tot + core(F, np.mod(np.matmul(h2[1][:, m_], np.broadcast_to(gam2[n_], (Bn, 32, 32))), p),
                                        np.mod(np.matmul(np.broadcast_to(gam1[m_], (Bn, 32, 32)), h1[1][:, n_]), p), left, right), p)
        return tot
def fast_p1p2(G, g, pts):
    p = G.p; F = G.F; B = len(pts); red = lambda X: np.mod(X, p); _P_[0] = p
    ins, segA, segB, segC = build(g); MAP = family_map(segA + segB + segC); mom = kin(pts, MAP)
    hx = ins['x'][0] if ins['x'] else None; hy = ins['y'][0] if ins['y'] else None
    one = np.ones(B, dtype=np.int64)
    def sl(q): return red(np.einsum('bn,nij->bij', np.mod(q, p).astype(np.float64), F.Gm))
    def pi_terms(q):
        q = mom(q); q2 = np.mod(np.einsum('bn,bn->b', q, q), p).astype(np.int64); qs = sl(q)
        return [(q2, None, None), ((p - 1)*one, qs, qs)]
    def v_terms(lab): return [(np.mod(c, p)*one, F.Gm[a], F.Gm[b_]) for c, a, b_ in F.Hterms[lab]]
    def vt_terms(lab):
        tr = int(np.trace(F.H[lab])); c0, s = (1, 1) if F.msign == 1 else (3, -1)
        return [(np.mod(c0*tr, p)*one, None, None)] + [(np.mod(s*c, p)*one, F.Gm[a], F.Gm[b_]) for c, a, b_ in F.Hterms[lab]]
    def mul(X, Y):
        if X is None: return Y
        if Y is None: return X
        return red(np.matmul(X, Y))
    def compose(outer, inner): return [(np.mod(cu*ct, p), mul(Lu, Lt), mul(Rt, Ru)) for cu, Lu, Ru in outer for ct, Lt, Rt in inner]
    def scal(c, terms): return [(np.mod(c*t, p), L, R) for t, L, R in terms]
    left0 = pi_terms(segC[0]); right0 = [(one, None, None)]
    for j, lab in enumerate(ins['C']):
        right0 = compose(v_terms(lab), right0); right0 = compose(pi_terms(segC[j+1]), right0)
    # vertex options: (C-side terms, gL, gR)
    xo = [(compose(vt_terms(hx), left0) if hx is not None else left0, None, None)]
    if hx is not None: xo += [(scal(p - 2, left0), hx, None), (scal(p - 2, left0), None, hx)]
    yo = [(compose(vt_terms(hy), right0) if hy is not None else right0, None, None)]
    if hy is not None: yo += [(scal(p - 2, right0), hy, None), (scal(p - 2, right0), None, hy)]
    cache = {}
    def HR(segs, labs, glab, key):
        if key not in cache: cache[key] = half_row(G, mom, segs, labs, glab)
        return cache[key]
    def HC(segs, labs, glab, key):
        if key not in cache: cache[key] = half_col(G, mom, segs, labs, glab)
        return cache[key]
    val = np.zeros(B, dtype=np.int64)
    for L, gLx, gRx in xo:
        for R, gLy, gRy in yo:
            # (P1_x, P2_y): aB = Jt_{gR(x)} S_B ; bA = S_A J_{gL(x)} ; gam1 = g'L(y), gam2 = g'R(y)
            aB = HR(segB, ins['B'], gRx, ('rB', gRx)); bA = HC(segA, ins['A'], gLx, ('cA', gLx))
            val = np.mod(val + index_sum(G, aB, _gam(G, gLy), bA, _gam(G, gRy), 'xy', L, R), p)
            # (P2_x, P1_y): bB = S_B J_{g'L(y)} ; aA = Jt_{g'R(y)} S_A ; gam1 = gR(x), gam2 = gL(x)
            bB = HC(segB, ins['B'], gLy, ('cB', gLy)); aA = HR(segA, ins['A'], gRy, ('rA', gRy))
            val = np.mod(val + index_sum(G, bB, _gam(G, gRx), aA, _gam(G, gLx), 'yx', L, R), p)
    return val
# ------------------------------------------------------------------ INSTR-D-0006: batched index sums for [P1P2]
def _tile_terms(terms, n, B):
    out = []
    for c, L, R in terms:
        cc = np.tile(c, n)
        tl = lambda M: None if M is None else (np.tile(M, (n, 1, 1)) if (M.ndim == 3 and M.shape[0] == B) else M)
        out.append((cc, tl(L), tl(R)))
    return out
def core_many(F, pairs, left, right):
    """sum over a list of (SA, SB) pairs (each (B,32,32)) of core(F, SA, SB, left, right), in one batched call"""
    if not pairs: return 0
    B = pairs[0][0].shape[0]; n = len(pairs)
    SA = np.concatenate([a for a, b in pairs]); SB = np.concatenate([b for a, b in pairs])
    v = core(F, SA, SB, _tile_terms(left, n, B), _tile_terms(right, n, B))
    return np.mod(v.reshape(n, B).sum(axis=0), F.p)
def index_sum_b(G, h1, gam1, h2, gam2, mode, left, right):
    """batched version of d5_core.index_sum (same formulas)"""
    p = G.p; F = G.F
    def sw(h, gam): return np.mod(np.einsum('br,rij->bij', h[1], gam), p)
    bc = lambda M, Bn: np.broadcast_to(M, (Bn, 32, 32))
    if mode == 'xy':
        if h1[0] == 's' and h2[0] == 's': return core(F, sw(h1, gam2), sw(h2, gam1), left, right)
        if h1[0] == 's':
            Gs = sw(h1, gam2); Bn = Gs.shape[0]
            return core_many(F, [(np.mod(np.matmul(Gs, h2[1][:, s_]), p), bc(gam1[s_], Bn)) for s_ in range(DIM)], left, right)
        if h2[0] == 's':
            Gt = sw(h2, gam1); Bn = Gt.shape[0]
            return core_many(F, [(bc(gam2[r_], Bn), np.mod(np.matmul(h1[1][:, r_], Gt), p)) for r_ in range(DIM)], left, right)
        Bn = h1[1].shape[0]
        return core_many(F, [(np.mod(np.matmul(bc(gam2[r_], Bn), h2[1][:, s_]), p), np.mod(np.matmul(h1[1][:, r_], bc(gam1[s_], Bn)), p))
                             for r_ in range(DIM) for s_ in range(DIM)], left, right)
    else:
        if h1[0] == 's' and h2[0] == 's': return core(F, sw(h2, gam2), sw(h1, gam1), left, right)
        if h1[0] == 's':
            Gn = sw(h1, gam2); Bn = Gn.shape[0]
            return core_many(F, [(np.mod(np.matmul(h2[1][:, m_], Gn), p), bc(gam1[m_], Bn)) for m_ in range(DIM)], left, right)
        if h2[0] == 's':
            Gm_ = sw(h2, gam1); Bn = Gm_.shape[0]
            return core_many(F, [(bc(gam2[n_], Bn), np.mod(np.matmul(Gm_, h1[1][:, n_]), p)) for n_ in range(DIM)], left, right)
        Bn = h1[1].shape[0]
        return core_many(F, [(np.mod(np.matmul(h2[1][:, m_], bc(gam2[n_], Bn)), p), np.mod(np.matmul(bc(gam1[m_], Bn), h1[1][:, n_]), p))
                             for m_ in range(DIM) for n_ in range(DIM)], left, right)
_src_fp = open(__file__ if '__file__' in dir() else 'd6_core.py').read() if False else None
def fast_p1p2_b(G, g, pts):
    """fast_p1p2 with batched index sums"""
    global index_sum
    saved = index_sum; index_sum = index_sum_b
    try: return fast_p1p2(G, g, pts)
    finally: index_sum = saved
