"""T03: Test 1 (decaying test function).  a = theta^j exp(-mu lam.lambar).  Formal covariance says
   Delta^j := Q(a_eps) - (Qa)_eps   (component theta^0 r^0)
            = lam^j <phi'> - <lam'^j phi'> - mu <Theta^j (lam'.r') phi'>  = 0,
with phi' = exp(-mu lam'.lambar'), Theta = eps g + rho chi, r' = eps Pbar(lambar', f) gbar at r = 0.
For mu > 0 the integrand vanishes exponentially at the forward locus, so only the log wall can contribute.
mu = 0 is Test 0 (T02), used as a check.  Per sample everything is exact: closed-form rho in the Grassmann
algebra, exact Berezin integration.  Environment CK_RATIONAL=1 replaces rho by the rational lift -eps u0/alpha_eps.

usage:  T03_test1.py S N NB SEED MODE [more]
  MODE = pointcheck : pointwise identity  integrand = -Q_f(Theta^0 phi')  at a generic point (f, chi independent)
  MODE = zquad      : N = nodes in u (p = u^2) and u', NB = tau-nodes on (0,1), then: tau-nodes on (1,inf), phi-nodes,
                      optional u-index range LO HI.  z = alpha0/(eps kappa) = -1 + tau e^{i phi}.  Use sumparts.py.
  MODE = mc         : N samples per batch, NB batches
  MODE = quad       : older grid in (rho, p, p', psi); does not resolve the forward locus; not used for the report
Output: Delta . lambar / |lam|^2 and the three terms.
Note: the first version of this script evaluated the barred projector in r' at lambar + eps fbar instead of at
lambar'.  Fixed; the pointcheck mode would fail otherwise.
"""
import numpy as np, json, sys, time
from grass import _PA, _PB, _PC, _PS, DIM, Bm
s = float(sys.argv[1]) if len(sys.argv) > 1 else 1.0
N = int(sys.argv[2]) if len(sys.argv) > 2 else 20000
nb = int(sys.argv[3]) if len(sys.argv) > 3 else 10
seed = int(sys.argv[4]) if len(sys.argv) > 4 else 20261121
mus = [0.0, 0.5, 2.0]
import os
RATIONAL = os.environ.get('CK_RATIONAL', '0') == '1'
eps = 1.0; t = 2.0
rng = np.random.default_rng(seed)
PAIRS = list(zip(_PA.tolist(), _PB.tolist(), _PC.tolist(), _PS.tolist()))
def bm(x, y):
    out = np.zeros_like(x)
    for A, B_, C, S in PAIRS:
        out[:, C] += S * x[:, A] * y[:, B_]
    return out
def cst(v, n):
    x = np.zeros((n, DIM), dtype=complex); x[:, 0] = v; return x
def Bpp(u, v): return np.einsum("ni,ij,nj->n", u, Bm, v)
def BpG(u, G): return np.einsum("ni,ij,njm->nm", u, Bm, G)          # plain vector, Grassmann vector
def BGG(G, H):
    out = np.zeros((G.shape[0], DIM), dtype=complex)
    for i in range(4):
        for j in range(4):
            if Bm[i, j] != 0: out += Bm[i, j] * bm(G[:, i], H[:, j])
    return out
def seg(a, b): return np.stack([a[:, 0]*b[:, 0], a[:, 0]*b[:, 1], a[:, 1]*b[:, 0], a[:, 1]*b[:, 1]], 1)
def tw(c): return np.stack([np.conj(c[:, 1]), -np.conj(c[:, 0])], 1)
def Jc(f): return np.stack([np.conj(f[:, 3]), -np.conj(f[:, 2]), -np.conj(f[:, 1]), np.conj(f[:, 0])], 1)

def frames_from_cd(c, d):
    f = seg(c, d); chi = seg(tw(c), tw(d))
    return f, chi, [f, seg(c, tw(d)), seg(tw(c), d)], [chi, seg(tw(c), d), seg(c, tw(d))]

def core(lam, lamc, f, chi, tb, tbb, raw=False):
    """lam, lamc: vector reps of lambda and lambdabar (n,4); f, chi pure; tb, tbb: frames of T_f and T_chi.
    Everything is holomorphic in (lam, lamc, f, chi); on the contour lamc = Jc(lam), chi = Jc(f)."""
    n = lam.shape[0]
    g = np.zeros((n, 4, DIM), dtype=complex); gb = np.zeros((n, 4, DIM), dtype=complex)
    for k in range(3):
        g[:, :, 1 << k] = tb[k]; gb[:, :, 1 << (3 + k)] = tbb[k]
    kap = Bpp(f, chi); a0 = Bpp(lam, chi); b0 = Bpp(lam, f); ae = a0 + eps*kap
    e = BGG(gb, g); a = BpG(chi, g); cc_ = BpG(f, gb); u0 = BpG(lam, g); v0 = BpG(lam, gb)
    L = np.log(ae/a0)
    E = [ae/a0 - 1]
    for k in range(1, 4): E.append(L**k*(ae/a0) - k*E[k-1])
    ua = bm(u0, a); vt = v0 - cc_*(a0/kap)[:, None]
    uav = bm(ua, vt); uac = bm(ua, cc_)
    rho = np.zeros((n, DIM), dtype=complex); ek = cst(1.0, n); fact = 1.0
    for k in range(4):
        if k > 0:
            ek = bm(ek, e); fact *= k
        Ak = L**(k+1)/((k+1)*kap); Bk = (L**(k+1)/(k+1) - (a0/ae)*E[k])/kap**2
        Ck = (E[k] - L**(k+1)/(k+1))/(kap*ae); Apk = L**(k+2)/((k+2)*kap)
        br = -u0*Ak[:, None] + a*(b0*Bk)[:, None] - uav*(Ck/kap)[:, None] - uac*(Apk/kap**2)[:, None]
        rho += bm(ek, br)/(kap**k*fact)[:, None]
    if RATIONAL:      # rational Q-covariant lift:  theta' = theta + eps P(lam + eps f, chi) g ,  rho = -eps u0/alpha_eps
        rho = -eps*u0/ae[:, None]
    ve = v0 + eps*cc_
    Pg = gb - chi[:, :, None]*(ve/ae[:, None])[:, None, :]                   # (P_nu gbar)^i
    lpb = lam + eps*f - (eps*b0/ae)[:, None]*chi                              # body of lam'
    lp = np.zeros((n, 4, DIM), dtype=complex); lp[:, :, 0] = lpb
    for i in range(4): lp[:, i] += bm(Pg[:, i], rho)
    nub = lamc + eps*chi; aeb = Bpp(nub, f)
    lbp = nub - f*(eps*Bpp(lamc, chi)/aeb)[:, None]                           # lambar' (vector rep)
    Db = 2*Bpp(lpb, lbp)                                                      # body of lam'.lambar'
    wr = bm(2*BpG(lbp, Pg), rho)                                              # nilpotent part of lam'.lambar'
    Th = eps*g + rho[:, None, :]*chi[:, :, None]                              # theta' - theta
    Xr = eps*(gb - f[:, :, None]*(BpG(lbp, gb)/aeb[:, None])[:, None, :])     # r' at r = 0  (= Pbar(lambar', f) gbar)
    Sr = 2*BGG(lp, Xr)                                                        # lam'.r'
    w = cst(1.0, n) - t*e + (t**2/2)*bm(e, e) - (t**3/6)*bm(bm(e, e), e)
    wtop = w[:, DIM-1]
    def avg(X): return bm(w, X)[:, DIM-1]/wtop
    res = {}; rawd = {}
    lam0 = lam[:, 0]
    for mu in mus:
        phi = (cst(1.0, n) - mu*wr)*np.exp(-mu*Db)[:, None]
        G1 = phi*lam0[:, None]; G2 = bm(lp[:, 0], phi); G3 = mu*bm(bm(Th[:, 0], Sr), phi)
        res[mu] = np.stack([avg(G1), avg(G2), avg(G3)], 1)/lam0[:, None]
        if raw: rawd[mu] = (bm(Th[:, 0], phi), G1 - G2 - G3)                  # (F, integrand) as Grassmann numbers
    return (res, rawd) if raw else res

def batch(n, nodes=None):
    lam = np.zeros((n, 4), dtype=complex); lam[:, 0] = s*eps
    def s3():
        z = rng.normal(size=(n, 2)) + 1j*rng.normal(size=(n, 2)); return z/np.linalg.norm(z, axis=1, keepdims=True)
    if nodes is None:
        rad = np.sqrt(rng.gamma(3.0, 1.0, size=n))
        c = s3()*np.sqrt(rad)[:, None]; d = s3()*np.sqrt(rad)[:, None]
    else:
        rad, p, pp, psi, ph2 = nodes
        c = np.stack([np.sqrt(p)*np.exp(-1j*psi), np.sqrt(1-p)*np.exp(1j*ph2)], 1)*np.sqrt(rad)[:, None]
        d = np.stack([np.sqrt(pp), np.sqrt(1-pp)], 1).astype(complex)*np.sqrt(rad)[:, None]
    f, chi, tb, tbb = frames_from_cd(c, d)
    return core(lam, Jc(lam), f, chi, tb, tbb), None

def pointcheck():
    """pointwise identity  integrand = -Q_f(Theta^0 phi'),  Q_f = d/d eta_1 + sum_k etabar_k d/dy_k,
    with a coordinate frame for T_chi (chi = chi(y), tbar_k = d chi/d y_k) and t_1 = f.  f and chi independent."""
    r2 = np.random.default_rng(99)
    def rc(k): return r2.normal(size=k) + 1j*r2.normal(size=k)
    lam = seg(rc(2)[None], rc(2)[None]); lamc = seg(rc(2)[None], rc(2)[None])
    cf, df = rc(2)[None], rc(2)[None]; f = seg(cf, df); tb = [f, seg(cf, rc(2)[None]), seg(rc(2)[None], df)]
    y0 = rc(3)
    def chi_frames(y):
        chi = y[2]*np.array([[1, y[1], y[0], y[0]*y[1]]])
        return chi, [y[2]*np.array([[0, 0, 1, y[1]]]), y[2]*np.array([[0, 1, 0, y[0]]]), np.array([[1, y[1], y[0], y[0]*y[1]]])]
    def FG(y):
        chi, tbb = chi_frames(y)
        return core(lam, lamc, f, chi, tb, tbb, raw=True)[1]
    base = FG(y0); h = 1e-5; outp = {}
    for mu in mus:
        F0, I0 = base[mu]
        QF = np.zeros(DIM, dtype=complex)
        for m in range(DIM):                       # left derivative w.r.t. generator 0 (lowest bit: sign +)
            if m & 1: QF[m ^ 1] += F0[0, m]
        for k in range(3):
            yp = y0.copy(); yp[k] += h; ym = y0.copy(); ym[k] -= h
            dF = (FG(yp)[mu][0] - FG(ym)[mu][0])/(2*h)
            gk = np.zeros((1, DIM), dtype=complex); gk[0, 1 << (3 + k)] = 1.0
            QF += bm(gk, dF)[0]
        outp[str(mu)] = {"|integrand|": float(np.linalg.norm(I0)), "|integrand + Q_f(F)|": float(np.linalg.norm(I0[0] + QF))}
    return outp
t0 = time.time()
mode = sys.argv[5] if len(sys.argv) > 5 else "mc"
if mode == "pointcheck":
    out = {"mode": "pointcheck", "rational_lift": RATIONAL, "results": pointcheck()}
elif mode == "mc":
    acc = {mu: [] for mu in mus}
    for b in range(nb):
        r, aux = batch(N)
        for mu in mus: acc[mu].append(r[mu])
    out = {"mode": "mc", "s": s, "samples": N*nb, "seed": seed, "eps": eps, "results": {}}
    for mu in mus:
        X = np.concatenate(acc[mu], 0); D = X[:, 0] - X[:, 1] - X[:, 2]
        n = len(D)
        out["results"][str(mu)] = {
            "Delta_mean": [float(D.real.mean()), float(D.imag.mean())], "Delta_stderr": float(D.std()/np.sqrt(n)),
            "term_lam<phi>": float(X[:, 0].real.mean()), "term_<lam' phi>": float(X[:, 1].real.mean()),
            "term_mu<Theta lam'.r' phi>": float(X[:, 2].real.mean()),
            "stderr_terms": [float(X[:, k].std()/np.sqrt(n)) for k in range(3)]}
elif mode == "quad":
    # deterministic quadrature: x = rad^2 (Gauss-Laguerre, weight x^2 e^-x /2), p = u^2, p' = u'^2 (Gauss-Legendre),
    # psi = arg alpha0 on (-pi, pi) (Gauss-Legendre: the log wall sits at the end points), other phases fixed
    from scipy import special
    nx, nu, npsi = N, nb, int(sys.argv[6])
    # radial rule: N > 0  -> Gauss-Laguerre in x = rad^2 ;  N < 0 -> |N| Gauss-Legendre nodes in rad on (0, 6)
    if nx > 0:
        xg, wx = special.roots_genlaguerre(nx, 2.0); wx = wx/2.0
    else:
        rg, wr = np.polynomial.legendre.leggauss(-nx); rg = 3.0*(rg + 1); wr = 3.0*wr
        xg = rg**2; wx = wr*rg**5*np.exp(-rg**2)
    lo, hi = (int(sys.argv[8]), int(sys.argv[9])) if len(sys.argv) > 9 else (0, len(xg))
    xg, wx = xg[lo:hi], wx[lo:hi]
    ug, wu = np.polynomial.legendre.leggauss(nu); ug = 0.5*(ug + 1); wu = 0.5*wu*2*ug      # dp = 2u du
    pg, wp = np.polynomial.legendre.leggauss(npsi); pg = np.pi*pg; wp = wp/2.0             # dpsi/(2 pi)
    X_, U_, V_, P_ = np.meshgrid(xg, ug, ug, pg, indexing="ij")
    W_ = np.einsum("i,j,k,l->ijkl", wx, wu, wu, wp).ravel()
    rad = np.sqrt(X_.ravel()); p = U_.ravel()**2; pp = V_.ravel()**2; psi = P_.ravel()
    ph2 = float(sys.argv[7]) if len(sys.argv) > 7 else 0.0
    tot = {mu: np.zeros(3, dtype=complex) for mu in mus}
    M = len(W_); step = 20000
    for i0 in range(0, M, step):
        sl = slice(i0, min(M, i0 + step)); n = sl.stop - sl.start
        r, aux = batch(n, (rad[sl], p[sl], pp[sl], psi[sl], np.full(n, ph2)))
        for mu in mus: tot[mu] += (W_[sl][:, None]*r[mu]).sum(0)
    out = {"mode": "quad", "s": s, "nodes": [nx, nu, nu, npsi], "phase2": ph2, "weight_sum": float(W_.sum()), "results": {}}
    for mu in mus:
        T = tot[mu]; D = T[0] - T[1] - T[2]
        out["results"][str(mu)] = {"Delta": [float(D.real), float(D.imag)], "term_lam<phi>": float(T[0].real),
            "term_<lam' phi>": float(T[1].real), "term_mu<Theta lam'.r' phi>": float(T[2].real)}
if mode == "zquad":
    # nodes: p = u^2, p' = u'^2 (Gauss-Legendre, nu each); z = alpha0/(eps kappa) = -1 + tau e^{i phi}:
    # polar coordinates centred on the forward locus z = -1; the log wall is the ray phi = 0, tau < 1.
    nu, nt1, nt2, nphi = N, nb, int(sys.argv[6]), int(sys.argv[7])
    lo, hi = (int(sys.argv[8]), int(sys.argv[9])) if len(sys.argv) > 9 else (0, nu)
    ug, wu = np.polynomial.legendre.leggauss(nu); ug = 0.5*(ug + 1); wu = 0.5*wu*2*ug
    y1, w1 = np.polynomial.legendre.leggauss(nt1); y1 = 0.5*(y1 + 1); w1 = 0.5*w1
    y2, w2 = np.polynomial.legendre.leggauss(nt2); y2 = 0.5*(y2 + 1); w2 = 0.5*w2
    tau = np.concatenate([y1, 1.0/y2]); wt = np.concatenate([w1, w2/y2**2])
    pg, wp = np.polynomial.legendre.leggauss(nphi); pg = np.pi*(pg + 1); wp = np.pi*wp
    tot = {mu: np.zeros(3, dtype=complex) for mu in mus}; wsum = 0.0
    T_, F_ = np.meshgrid(tau, pg, indexing="ij"); WTF = np.outer(wt, wp)
    z = (-1 + T_*np.exp(1j*F_)).ravel(); wz = (WTF*T_).ravel()
    for i in range(lo, hi):
        for j in range(nu):
            p = ug[i]**2; pp = ug[j]**2; P = p*pp
            rad = s*np.sqrt(P)/np.abs(z)
            wgt = wu[i]*wu[j]*rad**5*np.exp(-rad**2)*(s*np.sqrt(P)/np.abs(z)**3)*wz/(2*np.pi)
            keep = (rad < 9.0) & (wgt > 1e-18)
            n = int(keep.sum()); wsum += wgt.sum()
            r, aux = batch(n, (rad[keep], np.full(n, p), np.full(n, pp), np.angle(z[keep]), np.zeros(n)))
            for mu in mus: tot[mu] += (wgt[keep][:, None]*r[mu]).sum(0)
    out = {"mode": "zquad", "rational_lift": RATIONAL, "s": s, "nodes": [nu, nu, nt1, nt2, nphi], "u_index_range": [lo, hi], "weight_sum": float(wsum), "results": {}}
    for mu in mus:
        T = tot[mu]; D = T[0] - T[1] - T[2]
        out["results"][str(mu)] = {"Delta": [float(D.real), float(D.imag)], "term_lam<phi>": float(T[0].real),
            "term_<lam' phi>": float(T[1].real), "term_mu<Theta lam'.r' phi>": float(T[2].real)}
out["seconds"] = round(time.time() - t0, 1)
print(json.dumps(out, indent=1))
