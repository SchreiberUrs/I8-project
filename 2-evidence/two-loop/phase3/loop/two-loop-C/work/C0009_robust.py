"""C9.1(b) (track C): robustness of the localized channel Omega o Q^19 on the normal line (generic lbar).

Variations (one prime; env RUNS selects): placements of Lambda (LAMV 0..4), Lambda's (LSEED: new w, y; LSTAR: other
frozen cone point), eps-sets (ASET), lbar (LBSEED), and the NORMAL DIRECTION.  The normal direction is varied through
covariance: for g in Spin(11) with g e0 = c e0 (parabolic P_W, W = {v : G(v) e0 = 0}),
    Omega(e0 + t e7; lbar, k, legs) = Omega(e0 + t' g e7; g lbar, g k, g legs),
so the line through e0 in the normal direction g^-1 e7 with data (lbar, k, legs) is the line e0 + t e7 with data
(g lbar, g k, g legs).  We take O = Cayley(X) in SO(11) for a random X in the parabolic algebra (X W in W), transform A's
momenta by O, rebuild the legs by Pin frames at the new momenta (generic polarizations) and take a generic lbar; O|_W is
a generic GL(W) element, so g^-1 e7 is a different point of the Gr(2,5) fibre.
For each run: orders of S (S t^25 polynomial), I_theta, det B; Laurent of Omega_loc and Omega_loc/det B at t = 0.
"""
import os as _os, sys, json, time
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import numpy as np
from flint import nmod_mat
import C0008_localized as L
from C0008_localized import interp_check, mmod, inv
from C0004_bghost import P, G
from C0006_vacclass import cone_points

ETA = L.ETA


def nullspace(rows):
    M = nmod_mat([[int(x) % P for x in r] for r in rows], P)
    R, rk = M.rref()
    n = M.ncols()
    piv = [next(j for j in range(n) if int(R[i, j])) for i in range(rk)]
    out = []
    for f in [j for j in range(n) if j not in piv]:
        v = np.zeros(n, dtype=np.int64); v[f] = 1
        for i, pj in enumerate(piv):
            v[pj] = (-int(R[i, f])) % P
        out.append(v)
    return out


def parabolic_O(seed, l0):
    """O in SO(11, ETA) mod P with O W = W, W = {v : Gam(v) l0 = 0}; Cayley transform of a random parabolic X."""
    cols = np.stack([G[a].dot(l0) % P for a in range(11)], axis=1)       # 32 x 11
    W = nullspace(cols.tolist())                                         # basis of W (vectors in C^11)
    annW = nullspace([w.tolist() for w in W])                            # covectors xi with xi.w = 0
    pairs = [(a, b) for a in range(11) for b in range(a + 1, 11)]
    # X = ETA A, A antisymmetric (ETA = ETA^-1); condition xi . X w = 0
    eqs = []
    for xi in annW:
        for w in W:
            row = []
            for (a, b) in pairs:
                A = np.zeros((11, 11), dtype=np.int64); A[a, b] = 1; A[b, a] = P - 1
                X = (ETA % P).dot(A) % P
                row.append(int(xi.astype(object).dot(X.astype(object)).dot(w.astype(object)) % P))
            eqs.append(row)
    sol = nullspace(eqs)
    rng = np.random.default_rng(seed)
    coef = rng.integers(0, P, len(sol))
    avec = sum(int(c) * s for c, s in zip(coef, sol)) % P
    A = np.zeros((11, 11), dtype=np.int64)
    for (a, b), v in zip(pairs, avec):
        A[a, b] = v; A[b, a] = (-v) % P
    X = (ETA % P).dot(A) % P
    I = np.eye(11, dtype=np.int64)
    Minv = nmod_mat(((I - X) % P).tolist(), P).inv()
    Minv = np.array([[int(Minv[i, j]) for j in range(11)] for i in range(11)], dtype=np.int64)
    O = mmod(Minv, (I + X) % P)
    assert np.all((mmod(mmod(O.T, ETA % P), O) - ETA) % P == 0)
    # O preserves W
    for w in W:
        Ow = mmod(O, w.reshape(11, 1)).reshape(11)
        assert all(int(xi.astype(object).dot(Ow.astype(object)) % P) == 0 for xi in annW)
    # O|_W: generic? (matrix of O restricted to W in the basis W)
    return O, len(W), len(sol)


def build(cfg):
    if 'LBSEED' in cfg:
        _os.environ['LBSEED'] = str(cfg['LBSEED'])
    else:
        _os.environ['LBSEED'] = '424242'
    st = L.Setup(lamv=cfg.get('LAMV', 0), Aset=tuple(cfg.get('ASET', (0, 1, 2, 3))))
    info = {}
    if 'LSEED' in cfg:
        r2 = np.random.default_rng(cfg['LSEED'])
        st.w = r2.integers(0, P, 32)
        st.y = [r2.integers(0, P, 32) for _ in range(3)]
    if 'LSTAR' in cfg:
        st.lam_star = cone_points(1, cfg['LSTAR'])[0]
    if 'OSEED' in cfg:
        O, dW, dpar = parabolic_O(cfg['OSEED'], st.l0)
        info.update(dimW=dW, dim_parabolic=dpar)
        st.p_low = [mmod(O, p.reshape(11, 1)).reshape(11) for p in st.p_low]
        st.k_low = [mmod(O, k.reshape(11, 1)).reshape(11) for k in st.k_low]
        rng = np.random.default_rng(cfg['OSEED'] + 1)
        st.frames = [L.frame(pl, rng) for pl in st.p_low]
    return st, info


def run(cfg, NS=40, NI=16, NB=20):
    t0 = time.time()
    st, info = build(cfg)
    Om = np.random.default_rng(2026112005).integers(-5, 6, (23, 32)) % P
    ts = list(range(2, 2 + NS + 4))
    Sv, Iv, Bv = {}, {}, {}
    for i, t in enumerate(ts):
        Sv[t], _ = st.S(t)
        Uc = [(u[0] + t * u[1]) % P for u in st.Upar]
        Bv[t] = int(nmod_mat([[int(x) for x in row] for row in mmod(Om, np.stack(Uc, axis=1))], P).det())
        if i < NI + 4:
            Iv[t] = st.itheta(t)
    Sc, Sok = interp_check(Sv, ts[:NS], ts[NS:], 25)
    Ic, Iok = interp_check(Iv, ts[:NI], ts[NI:NI + 4], 0)
    Bc, Bok = interp_check(Bv, ts[:NB], ts[NB:NB + 4], 0)
    low = lambda c: next((e for e, x in enumerate(c) if x), None)
    prod = {}
    for e1, c1 in enumerate(Ic):
        for e2, c2 in enumerate(Sc):
            if c1 and c2:
                prod[e1 + e2 - 25] = (prod.get(e1 + e2 - 25, 0) + c1 * c2) % P
    lau = {e: v for e, v in sorted(prod.items()) if v}
    # series division by det B
    vB = low(Bc); dB = {e: c for e, c in enumerate(Bc) if c}
    out_ = {}
    if lau:
        rem = dict(lau); nmin = min(lau); idd = inv(Bc[vB])
        for k in range(30):
            e = nmin + k
            q = rem.get(e, 0) % P * idd % P
            if q:
                out_[e - vB] = q
                for de, dc in dB.items():
                    rem[e + de - vB] = (rem.get(e + de - vB, 0) - q * dc) % P
    res = dict(cfg={k: (list(v) if isinstance(v, tuple) else v) for k, v in cfg.items()}, info=info,
               verified=dict(S=Sok, I=Iok, B=Bok),
               S_order=None if low(Sc) is None else low(Sc) - 25, I_order=low(Ic), detB_order=vB,
               Omega_loc_leading=(min(lau), lau[min(lau)]) if lau else None,
               withB_leading=(min(out_), out_[min(out_)]) if out_ else None,
               withB_tminus5_or_worse={str(e): v for e, v in out_.items() if e <= -5},
               seconds=round(time.time() - t0, 1))
    return res


RUNS = {
    'LAMV1': dict(LAMV=1), 'LAMV3': dict(LAMV=3), 'LAMV4': dict(LAMV=4),
    'LAM2': dict(LSEED=5151), 'LAM3': dict(LSEED=6262, LSTAR=4242),
    'ASET3': dict(ASET=(7, 11, 16, 22)),
    'LB3': dict(LBSEED=31337),
    'NORM1': dict(OSEED=101, LBSEED=2718), 'NORM2': dict(OSEED=202, LBSEED=1618), 'NORM3': dict(OSEED=303, LBSEED=1414),
    # the four-subsets of A' = {0,...,4} (for the (4,Theta) part of Omega o Q^18)
    'AS0124': dict(ASET=(0, 1, 2, 4)), 'AS0134': dict(ASET=(0, 1, 3, 4)), 'AS0234': dict(ASET=(0, 2, 3, 4)),
    'AS1234': dict(ASET=(1, 2, 3, 4)),
    # four-subsets of A6 = {1,...,6} (slots of the E1Theta / (4,2) computations)
    'AS3456': dict(ASET=(3, 4, 5, 6)), 'AS1256': dict(ASET=(1, 2, 5, 6)), 'AS1346': dict(ASET=(1, 3, 4, 6)),
}

if __name__ == '__main__':
    names = _os.environ.get('RUNS', ','.join(RUNS)).split(',')
    allres = {}
    for nm in names:
        r = run(RUNS[nm])
        allres[nm] = r
        print(nm, json.dumps(r), flush=True)
        json.dump(allres, open('C0009-robust%s%s.json' % (_os.environ.get('OUTSUF', ''), L.H.SUF), 'w'), indent=1,
                  default=str)
