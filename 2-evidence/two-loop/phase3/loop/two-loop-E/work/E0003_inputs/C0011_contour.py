"""C11.1(b) (track C): pilot double expansion on the Euclidean-contour lines.

The spinor pairing C pairs e_i with e_{31-i}, so the contour partner of lambda(t) = e0 + t e7 is the conjugate line
lbar(s) = e31 + s e24 (pure; Cartan at s = 0; s = conj(t) on the contour).  Here: the Q^19 channel (m = 4),
Omega_loc(t, s) = I_theta(t) S(t, s), with
  * lbar = lbar(s) for a list of s values (A's own fixture is s = 1);
  * generic kinematics: A's momenta rotated by a random O in SO(11) (Cayley transform), legs rebuilt by Pin frames
    (avoids A's R0 = 0 degeneracy);
  * FIXED eps-insertions (19 random spinors eps_k, insertions eps_k . r), as in the Ward identity, instead of the
    coordinate functions of an s-dependent basis: the 4 operator slots are a basis of K(s) = R_lbar(s) cap ker(eps),
    the 19 regulator slots a complement, and S is multiplied by det[eps_k(b_j)]_{j in complement} / vol(b),
    vol(b) = det[b_1..b_23 | N_1..N_9] with FIXED generic N (a flat measure on R_lbar; the canonical CK [dr]
    may differ by an lbar-dependent factor -- stated as a caveat).
Output per s: Laurent of Omega_loc/det B in t (orders, coefficients t^-5..t^-1); then each coefficient c_a(s) is
fitted as a rational function of s (Laurent at s = 0: pole order in s).
"""
import os as _os, sys, json, time
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import numpy as np
from flint import nmod_mat
import C0008_localized as L
from C0008_localized import mmod, unit, interp_check, inv
from C0004_bghost import P, G, C
from C0005_bcheck import XPoint
import C0005_zeromodes as ZM

ETA = L.ETA


def nullspace(rows, n):
    M = nmod_mat([[int(x) % P for x in r] for r in rows], P)
    R, rk = M.rref()
    piv = [next(j for j in range(n) if int(R[i, j])) for i in range(rk)]
    out = []
    for f in [j for j in range(n) if j not in piv]:
        v = np.zeros(n, dtype=np.int64); v[f] = 1
        for i, pj in enumerate(piv):
            v[pj] = (-int(R[i, f])) % P
        out.append(v)
    return out


def random_O(seed):
    rng = np.random.default_rng(seed)
    A = rng.integers(0, P, (11, 11)); A = (A - A.T) % P
    X = (ETA % P).dot(A) % P
    I = np.eye(11, dtype=np.int64)
    Mi = nmod_mat(((I - X) % P).tolist(), P).inv()
    Mi = np.array([[int(Mi[i, j]) for j in range(11)] for i in range(11)], dtype=np.int64)
    O = mmod(Mi, (I + X) % P)
    assert np.all((mmod(mmod(O.T, ETA % P), O) - ETA) % P == 0)
    return O


class Contour(L.Setup):
    def __init__(self, s, oseed=4711, eseed=99, **kw):
        super().__init__(**kw)
        self.s = s
        e = np.eye(32, dtype=np.int64)
        self.lb = (e[31] + s * e[24]) % P
        O = random_O(oseed)
        self.p_low = [mmod(O, p.reshape(11, 1)).reshape(11) for p in self.p_low]
        self.k_low = [mmod(O, k.reshape(11, 1)).reshape(11) for k in self.k_low]
        rng = np.random.default_rng(oseed + 1)
        self.frames = [L.frame(pl, rng) for pl in self.p_low]
        # zero-mode U columns for this lbar (same x-basis rule as L.Setup)
        Gl = [G[a].dot(self.lb) % P for a in range(11)]
        xs = []
        for i in range(32):
            cand = Gl + xs + [unit(i)]
            if nmod_mat([list(map(int, v)) for v in cand], P).rank() == 9 + len(xs) + 1:
                xs.append(unit(i))
        self.Upar = [ZM.u_map(self.lb, [self.l0, self.l1], x) for x in xs]
        # R_lbar, fixed eps, K = R cap ker(eps), complement
        rows = [[int(x) for x in (self.lb.astype(object).dot(C.astype(object)).dot(G[a].astype(object)) % P)] for a in range(11)]
        Rb = nullspace(rows, 32)
        assert len(Rb) == 23, len(Rb)
        er = np.random.default_rng(eseed)
        self.eps = [er.integers(0, P, 32) for _ in range(19)]
        self.Nfix = [er.integers(0, P, 32) for _ in range(9)]
        # coefficients of eps_k on the basis Rb: E[k, j] = eps_k . Rb_j
        E = np.array([[int(self.eps[k].astype(object).dot(Rb[j].astype(object)) % P) for j in range(23)] for k in range(19)], dtype=np.int64)
        kc = nullspace(E.tolist(), 23)                              # coefficient vectors spanning K
        assert len(kc) == 4
        Kb = [sum(int(c[j]) * Rb[j].astype(object) for j in range(23)) % P for c in kc]
        Kb = [np.array(v, dtype=np.int64) for v in Kb]
        comp = []
        for j in range(23):
            cand = Kb + comp + [Rb[j]]
            if nmod_mat([list(map(int, v)) for v in cand], P).rank() == 4 + len(comp) + 1:
                comp.append(Rb[j])
        assert len(comp) == 19
        self.rbasis = Kb + comp
        self.A = [0, 1, 2, 3]
        self.B = list(range(4, 23))
        epsmin = int(nmod_mat([[int(self.eps[k].astype(object).dot(comp[j].astype(object)) % P) for j in range(19)] for k in range(19)], P).det())
        vol = int(nmod_mat([[int(v[i]) for v in self.rbasis + self.Nfix] for i in range(32)], P).det())
        self.Fs = epsmin * inv(vol) % P


def ratfit(xs, ys, nchk=3):
    """smallest-degree N/D with N(x_i) = y_i D(x_i) on len(xs)-nchk points, verified on nchk; order at x = 0."""
    n = len(xs) - nchk
    if all(y % P == 0 for y in ys):
        return dict(zero=True)
    for tot in range(0, n - 1):
        for dd in range(0, tot + 1):
            dn = tot - dd
            rows = [[pow(x, k, P) for k in range(dn + 1)] + [(-y * pow(x, k, P)) % P for k in range(dd + 1)]
                    for x, y in zip(xs[:n], ys[:n])]
            ns = nullspace(rows, dn + dd + 2)
            if not ns:
                continue
            v = ns[0]
            Nc, Dc = [int(c) for c in v[:dn + 1]], [int(c) for c in v[dn + 1:]]
            if not any(Dc):
                continue
            ev = lambda cs, x: sum(c * pow(x, k, P) for k, c in enumerate(cs)) % P
            if all(ev(Nc, x) == y * ev(Dc, x) % P for x, y in zip(xs[n:], ys[n:])) and all(ev(Dc, x) for x in xs):
                oN = next((k for k, c in enumerate(Nc) if c), None)
                oD = next((k for k, c in enumerate(Dc) if c), None)
                return dict(degN=dn, degD=dd, order_at_0=(None if oN is None else oN - oD),
                            leading=(None if oN is None else Nc[oN] * inv(Dc[oD]) % P))
    return dict(fit=None)


def run_s(s, NS=40):
    st = Contour(s)
    Om = np.random.default_rng(2026112005).integers(-5, 6, (23, 32)) % P
    ts = list(range(2, 2 + NS + 4))
    Sv, Iv, Bv = {}, {}, {}
    for i, t in enumerate(ts):
        Sv[t], _ = st.S(t)
        Uc = [(u[0] + t * u[1]) % P for u in st.Upar]
        Bv[t] = int(nmod_mat([[int(x) for x in row] for row in mmod(Om, np.stack(Uc, axis=1))], P).det())
        if i < 20:
            Iv[t] = st.itheta(t)
    Sc, Sok = interp_check(Sv, ts[:NS], ts[NS:], 25)
    Ic, Iok = interp_check(Iv, ts[:16], ts[16:20], 0)
    Bc, Bok = interp_check(Bv, ts[:20], ts[20:24], 0)
    prod = {}
    for e1, c1 in enumerate(Ic):
        for e2, c2 in enumerate(Sc):
            if c1 and c2:
                prod[e1 + e2 - 25] = (prod.get(e1 + e2 - 25, 0) + c1 * c2 * st.Fs) % P
    lau = {e: v for e, v in sorted(prod.items()) if v}
    vB = next(e for e, x in enumerate(Bc) if x)
    out_ = {}
    if lau:
        rem = dict(lau); nmin = min(lau); idd = inv(Bc[vB]); dB = {e: c for e, c in enumerate(Bc) if c}
        for k in range(14):
            e = nmin + k
            q = rem.get(e, 0) % P * idd % P
            if q:
                out_[e - vB] = q
                for de, dc in dB.items():
                    rem[e + de - vB] = (rem.get(e + de - vB, 0) - q * dc) % P
    return dict(s=s, verified=dict(S=Sok, I=Iok, B=Bok), S_order=next((e for e, x in enumerate(Sc) if x), None) - 25,
                detB_order=vB, Fs=st.Fs, withB={e: out_.get(e, 0) for e in range(-6, 3)})


if __name__ == '__main__':
    t0 = time.time()
    svals = [int(x) for x in _os.environ.get('SVALS', ','.join(str(x) for x in range(1, 25))).split(',')]
    res = []
    for s in svals:
        r = run_s(s)
        res.append(r)
        print('s', s, r['verified'], 'S order', r['S_order'], 'detB order', r['detB_order'], 'coeffs t^-6..t^2', r['withB'],
              round(time.time() - t0, 1), flush=True)
    # each coefficient c_a(s) as a rational function N/D (rational reconstruction mod P), and its order at s = 0
    fits = {}
    ss = [r['s'] for r in res]
    for a in range(-6, 3):
        vals = [r['withB'][a] for r in res]
        fits[a] = ratfit(ss, vals)
        print('c_%d(s):' % a, fits[a], flush=True)
    json.dump(dict(prime=P, runs=res, fits={str(k): v for k, v in fits.items()}, seconds=round(time.time() - t0, 1)),
              open('C0011-contour-m4%s.json' % L.H.SUF, 'w'), indent=1, default=str)
