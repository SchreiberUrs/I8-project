"""C14.1 (track C): Fable's P5 on the EXACT derivative terms of CK's b and R, with the push-forward of each d/dlambda.

Smoothing (3.7), bosonic body, reading (R) (real translation; C13.1): for an operator  v^beta(l, lb, r) d/dl^beta ,
conjugation by the translation F: l -> l' = pi_fb(l + eps f) gives the vector field
     V_eps(l) = < P(l, fb) v(l', lb', r') >_f ,    P(l, fb) = dF^{-1} at l' (projector onto T_l along N(fb)), AT THE
ORIGINAL POINT (Fable REPORT-ck-smoothing, sec. 3.4);  lb' = -C conj(l'),  r' = Pbar(lb', f) r0.
Operators (coefficients exact; momenta, D-spinors and r's contracted with fixed random tensors):
  b1N  (CK 2.30):  eta^-2 L1_{ab,cd} [ (l g^{abcij} l) g^{dk} + 2/7 (l g^{acijk} l) g^{bd} ] N_[ij} p_k] ,  N_ij -> (G_i G_j l)
  R2   (Karlsson C.1b):  eta^-3 L2_{ab,cd,ef} (l g^{ef} l) u^a (G^b G^c G^d l)
  b2a  (CK 2.30, first b2 structure):  eta^-3 L2_{ab,cd,ef} (l g^{ab} l)(l g^{cdeij} l) (G^f G_i G_j d)
(For omega the vector is G...l or G...d without C; overall constants and signs do not matter for the tests.)
Tests, on the two normal lines l = e0 + t e7 and e0 + t e11 through the Cartan point e0 (common random numbers):
  (i)  bounded as t -> 0;
  (ii) the limits on the two lines agree?  (paired difference at t = 1e-6, against its sampling error);
  (iii) ambient fibre component: the part of V in the normal space N = span{e_k, k in KN} orthogonal to the line
        direction.  O(t) = regular in C's chart; O(1) = 1/t in the chart's fibre components (Fable's P5).
Controls: a regular tangent field (Lorentz generator w_ij G^i G^j l, op 'lor'); the same without the push-forward (< v(l') >, the coefficient at the translated point) and the unsmoothed v(l).
SAMPLED (floating point).
"""
import os as _os, sys, json, time, itertools
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import numpy as np
from C0013_ck37_num import (G, C, CG, CG2, G2, S, AX, eta, two_form, flow, sample_f, bar, projector, SF)

KN = [7, 11, 13, 14, 19, 21, 22, 25, 26, 28]           # normal directions at e0 (checked: e0 + t e_k pure, non-Cartan)
E = np.eye(32, dtype=complex)

SETS5 = list(itertools.combinations(AX, 5))
CB5 = np.array([C.dot(G[a].dot(G[b]).dot(G[c]).dot(G[d]).dot(G[e])) for (a, b, c, d, e) in SETS5])
IDX5, SGN5, SID5 = [], [], []
for si, s in enumerate(SETS5):
    for p in itertools.permutations(range(5)):
        IDX5.append(np.ravel_multi_index(tuple(s[q] for q in p), (11,) * 5)); SGN5.append(SF.psign(list(p))); SID5.append(si)
IDX5, SGN5, SID5 = np.array(IDX5), np.array(SGN5), np.array(SID5)
G3 = np.zeros((11, 11, 11, 32, 32), dtype=complex)
for b, c, d in itertools.permutations(AX, 3):
    G3[b, c, d] = G[b].dot(G[c]).dot(G[d])
GG = np.zeros((11, 11, 32, 32), dtype=complex)
for i, j in itertools.permutations(AX, 2):
    GG[i, j] = G[i].dot(G[j])
Sg = S.astype(complex)


GP = [G[a] if S[a] > 0 else 1j * G[a] for a in AX]          # compact real form: GP_a GP_b anti-Hermitian (checked)
GEN = [GP[a].dot(GP[b]) / 2 for a in AX for b in AX if a < b]


def sample_f_haar(rng, K=8, sig=1.5):
    """f = rho U (e0 + c e7)/|.|, U a product of K exponentials of random compact so(11) elements (close to Haar on the
    compact Spin(11), which acts unitarily and commutes with the bar map: checked), c complex Gaussian (cohomogeneity
    parameter), |f|^2 ~ Gamma(23).  Spin(11)-invariant up to the mixing of the random walk."""
    from scipy.linalg import expm
    U = np.eye(32, dtype=complex)
    for _ in range(K):
        U = expm(sum(rng.normal() * sig * g for g in GEN)).dot(U)
    base = np.zeros(32, dtype=complex); base[0] = 1; base[7] = rng.normal() + 1j * rng.normal()
    f = U.dot(base)
    return f / np.linalg.norm(f) * np.sqrt(rng.gamma(23.0))


def five_form(l):
    v = np.einsum('x,sxy,y->s', l, CB5, l)
    T = np.zeros(11 ** 5, dtype=complex)
    T[IDX5] = SGN5 * v[SID5]
    return T.reshape((11,) * 5)


def low2(T):
    return T * Sg[:, None] * Sg[None, :]


def L_forms(lb, rs):
    return [low2(two_form(lb, lb))] + [low2(two_form(lb, r)) for r in rs]


def v_b1N(l, lb, rs, p):
    F0, F1 = L_forms(lb, rs[:1])
    L = np.einsum('ab,cd->abcd', F0, F1) - np.einsum('cd,ab->abcd', F0, F1)
    T5 = five_form(l)
    Y = np.einsum('abcd,abcij,dk->ijk', L, T5, np.diag(Sg)) + (2 / 7) * np.einsum('abcd,acijk,bd->ijk', L, T5, np.diag(Sg))
    Ya = (Y + np.einsum('ijk->jki', Y) + np.einsum('ijk->kij', Y)) / 3          # antisymmetrise over [ijk] (Y is antisym in ij)
    w = np.einsum('ijk,k,i,j->ij', Ya, p, Sg, Sg)
    vec = np.einsum('ij,ijxy,y->x', w, GG, l)
    return vec / eta(l, lb) ** 2


def L2_terms(lb, rs):
    F = L_forms(lb, rs[:2])
    return [(SF.psign(list(p)), F[p[0]], F[p[1]], F[p[2]]) for p in itertools.permutations(range(3))]


def v_R2(l, lb, rs, u):
    Lg = two_form(l, l)
    G3l = np.einsum('bcdxy,y->bcdx', G3, l)
    out = np.zeros(32, dtype=complex)
    for sg, A, B, Cc in L2_terms(lb, rs):
        out += sg * np.einsum('ab,cd,ef,ef,a,bcdx->x', A, B, Cc, Lg, u, G3l, optimize=True)
    return out / eta(l, lb) ** 3


def v_b2a(l, lb, rs, d):
    Lg = two_form(l, l)
    T5 = five_form(l)
    G3d = np.einsum('fijxy,y,i,j->fijx', G3, d, Sg, Sg)
    out = np.zeros(32, dtype=complex)
    for sg, A, B, Cc in L2_terms(lb, rs):
        out += sg * np.einsum('ab,cd,ef,ab,cdeij,fijx->x', A, B, Cc, Lg, T5, G3d, optimize=True)
    return out / eta(l, lb) ** 3


def fibre_part(V, k):
    w = V[KN].copy()
    w[KN.index(k)] = 0
    return np.linalg.norm(w)


def lam_k(t, k):
    l = np.zeros(32, dtype=complex); l[0] = 1; l[k] = t
    return l


if __name__ == '__main__':
    t00 = time.time()
    N = int(_os.environ.get('NSAMP', '200')); eps = 0.3
    ops = _os.environ.get('OPS', 'b1N,R2,b2a').split(',')
    ts = [float(x) for x in _os.environ.get('TS', '1e-2,1e-4,1e-6').split(',')]
    rng = np.random.default_rng(1401)
    fs = [sample_f(rng) for _ in range(N)]
    r0s = [rng.normal(size=32) + 1j * rng.normal(size=32) for _ in range(2)]
    p = rng.normal(size=11) + 1j * rng.normal(size=11)
    u = rng.normal(size=11) + 1j * rng.normal(size=11)
    dsp = rng.normal(size=32) + 1j * rng.normal(size=32)
    wlor = rng.normal(size=(11, 11)); wlor = wlor - wlor.T
    fn = {'b1N': lambda l, lb, rs: v_b1N(l, lb, rs, p), 'R2': lambda l, lb, rs: v_R2(l, lb, rs, u),
          'b2a': lambda l, lb, rs: v_b2a(l, lb, rs, dsp),
          'lor': lambda l, lb, rs: np.einsum('ij,ijxy,y->x', wlor, GG, l)}    # control: a regular field (Lorentz)
    out = {}
    for op in ops:
        res = {}
        for k in (7, 11):
            for t in ts:
                l = lam_k(t, k); lb = bar(l)
                vraw = fn[op](l, lb, [projector(lb, l)[0].dot(r) for r in r0s])
                pushed, nopush = [], []
                for f in fs:
                    fb = bar(f)
                    lp = flow(l, fb, f, eps, 1.0); lbp = bar(lp)
                    Pb = projector(lbp, f)[0]
                    v = fn[op](lp, lbp, [Pb.dot(r) for r in r0s])
                    pushed.append(projector(l, fb)[0].dot(v)); nopush.append(v)
                pushed, nopush = np.array(pushed), np.array(nopush)
                res[(k, t)] = (pushed, nopush)
                mp, mn = pushed.mean(0), nopush.mean(0)
                rec = dict(op=op, line=k, t=t, unsmoothed_norm=float(np.linalg.norm(vraw)),
                           unsmoothed_fibre=float(fibre_part(vraw, k)),
                           pushed_norm=float(np.linalg.norm(mp)), pushed_se=float(np.linalg.norm(pushed.std(0)) / np.sqrt(N)),
                           pushed_fibre=float(fibre_part(mp, k)),
                           nopush_norm=float(np.linalg.norm(mn)), nopush_se=float(np.linalg.norm(nopush.std(0)) / np.sqrt(N)))
                out.setdefault(op, []).append(rec)
                print({a: (float('%.4g' % b) if isinstance(b, float) else b) for a, b in rec.items()}, round(time.time() - t00, 1), flush=True)
        # paired differences between the lines at the smallest t, and within a line between the two smallest t
        tmin, t2 = ts[-1], ts[-2]
        for lab, a, b in (('pushed', 0, 0), ('nopush', 1, 1)):
            dl = res[(7, tmin)][a] - res[(11, tmin)][b]
            dt = res[(7, t2)][a] - res[(7, tmin)][b]
            rec = dict(op=op, kind=lab, lines_diff=float(np.linalg.norm(dl.mean(0))),
                       lines_diff_se=float(np.linalg.norm(dl.std(0)) / np.sqrt(N)),
                       t_diff_same_line=float(np.linalg.norm(dt.mean(0))), t_diff_se=float(np.linalg.norm(dt.std(0)) / np.sqrt(N)))
            out.setdefault(op + '_paired', []).append(rec)
            print(rec, flush=True)
        json.dump(dict(eps=eps, N=N, ts=ts, results=out), open('C0014-deriv%s.json' % _os.environ.get('OUTSUF', ''), 'w'), indent=1)
