"""C11.1(b) (track C): order at the conjugate face (s -> 0) of the S-sides of three sectors, on the contour lines.

lambda(t) = e0 + t e7, lbar(s) = e31 + s e24 (s = conj t on the contour), generic kinematics (random SO(11)),
FIXED eps-insertions; the operator slots are a basis of K(s) = R_lbar(s) cap ker(eps) (dim = number of operator r's),
normalized by the flat-measure factor F(s) = det[eps|complement]/vol (regular at s = 0, C0011_contour).
At a fixed generic t0 the normalized value  V(s) = S-side(t0, s) F(s) / det B(t0, s)  is a rational function of s;
its order at s = 0 is the minimal s-order over all t-Laurent coefficients (generic t0).
Sectors: m = 4 skeleton (Q^19 channel; 19 eps), E1 S-side (one external R1, generic functional u; 18 eps),
E2 S-side (two external R1, generic rank-one u (x) u'; 17 eps).
"""
import os as _os, sys, json, time
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
_os.environ.setdefault('A6', '0,1,2,3,4,5')
import numpy as np
from flint import nmod_mat
import C0008_localized as L
from C0008_localized import mmod, unit, inv
from C0004_bghost import P, G, C
import C0005_zeromodes as ZM
from C0011_contour import random_O, nullspace, ratfit


def contourize(st, s, nslots, oseed=None, eseed=None):
    oseed = int(_os.environ.get('OSEED', '4711')) if oseed is None else oseed
    eseed = int(_os.environ.get('ESEED', '99')) if eseed is None else eseed
    e = np.eye(32, dtype=np.int64)
    st.lb = (e[31] + s * e[24]) % P
    O = random_O(oseed)
    p0, k0 = L.Setup().p_low, L.Setup().k_low
    st.p_low = [mmod(O, p.reshape(11, 1)).reshape(11) for p in p0]
    st.k_low = [mmod(O, k.reshape(11, 1)).reshape(11) for k in k0]
    rng = np.random.default_rng(oseed + 1)
    st.frames = [L.frame(pl, rng) for pl in st.p_low]
    Gl = [G[a].dot(st.lb) % P for a in range(11)]
    xs = []
    for i in range(32):
        cand = Gl + xs + [unit(i)]
        if nmod_mat([list(map(int, v)) for v in cand], P).rank() == 9 + len(xs) + 1:
            xs.append(unit(i))
    st.Upar = [ZM.u_map(st.lb, [st.l0, st.l1], x) for x in xs]
    rows = [[int(x) for x in (st.lb.astype(object).dot(C.astype(object)).dot(G[a].astype(object)) % P)] for a in range(11)]
    Rb = nullspace(rows, 32)
    assert len(Rb) == 23
    er = np.random.default_rng(eseed)
    neps = 23 - nslots
    eps = [er.integers(0, P, 32) for _ in range(neps)]
    if _os.environ.get('PIN', '0') == '1':
        eps[0] = tbar_grad(st.lb)                  # r . d_lbar tbar: one slot pinned to the conjugate normal direction
    Nfix = [er.integers(0, P, 32) for _ in range(9)]
    E = np.array([[int(eps[k].astype(object).dot(Rb[j].astype(object)) % P) for j in range(23)] for k in range(neps)], dtype=np.int64)
    kc = nullspace(E.tolist(), 23)
    assert len(kc) == nslots
    Kb = [np.array(sum(int(c[j]) * Rb[j].astype(object) for j in range(23)) % P, dtype=np.int64) for c in kc]
    comp = []
    for j in range(23):
        cand = Kb + comp + [Rb[j]]
        if nmod_mat([list(map(int, v)) for v in cand], P).rank() == nslots + len(comp) + 1:
            comp.append(Rb[j])
    st.rbasis = Kb + comp
    epsmin = int(nmod_mat([[int(eps[k].astype(object).dot(comp[j].astype(object)) % P) for j in range(neps)] for k in range(neps)], P).det())
    vol = int(nmod_mat([[int(v[i]) for v in st.rbasis + Nfix] for i in range(32)], P).det())
    return epsmin * inv(vol) % P


PIN_AB = None


def tbar_grad(lb):
    """gradient of tbar(lbar) = Bbar_(ab)(lbar) / lbar_31^2 (degree 0; (ab) a component with e31 g_ab e24 != 0)."""
    from C0004_bghost import bil
    global PIN_AB
    e = np.eye(32, dtype=np.int64)
    if PIN_AB is None:
        B0 = bil(e[31], e[24], 2) % P
        PIN_AB = tuple(int(x) for x in np.argwhere(B0)[0])
    a, b = PIN_AB
    Bab = int(bil(lb, lb, 2)[a, b]) % P
    l31 = int(lb[31]) % P
    g = np.zeros(32, dtype=np.int64)
    i2, i3 = inv(l31 * l31 % P), inv(pow(l31, 3, P))
    for i in range(32):
        d = int((bil(e[i], lb, 2)[a, b] + bil(lb, e[i], 2)[a, b])) % P
        g[i] = (d * i2 - (2 * Bab * i3 if i == 31 else 0)) % P
    return g


def detB(st, t):
    Om = np.random.default_rng(2026112005).integers(-5, 6, (23, 32)) % P
    Uc = [(u[0] + t * u[1]) % P for u in st.Upar]
    return int(nmod_mat([[int(x) for x in row] for row in mmod(Om, np.stack(Uc, axis=1))], P).det())


def value(sector, s, t0, u):
    if sector == 'm4':
        st = L.Setup()
        F = contourize(st, s, 4)
        st.A = [0, 1, 2, 3]; st.B = list(range(4, 23))
        v, _ = st.S(t0)
    elif sector == 'E1':
        from C0009_e1 import E1
        st = E1(Aprime=(0, 1, 2, 3, 4))
        F = contourize(st, s, 5)
        st.Ap = [0, 1, 2, 3, 4]; st.B = list(range(5, 23)); st.A = [0, 1, 2, 3]
        jx = int(_os.environ.get('EJX', '1'))            # external vertex (default 1, as in C0011)
        v, _ = st.omega(t0, ufix=u[jx], jxs=(jx,))
    else:
        from C0012_e2orders import E2
        st = E2(Aprime=(0, 1, 2, 3, 4))
        F = contourize(st, s, 6)
        j1, j2 = (int(x) for x in _os.environ.get('EPAIR', '1,3').split(','))   # vertex pair (default (1,3))
        v, _ = st.s_side(t0, (j1, j2), {j1: u[j1], j2: u[j2]})
    return v * F % P * inv(detB(st, t0)) % P


if __name__ == '__main__':
    t0_ = time.time()
    rng = np.random.default_rng(4321)
    u = {j: rng.integers(0, P, 32) for j in range(5)}
    sectors = _os.environ.get('SECTORS', 'm4,E1,E2').split(',')
    ss = list(range(1, int(_os.environ.get('NSV', '22')) + 1))
    res = {}
    for sec in sectors:
        for t0 in (5, 7):
            vals = [value(sec, s, t0, u) for s in ss]
            f = ratfit(ss, vals)
            res['%s_t%d' % (sec, t0)] = f
            print(sec, 't0', t0, f, round(time.time() - t0_, 1), flush=True)
    json.dump(dict(prime=P, s_values=ss, fits=res, seconds=round(time.time() - t0_, 1)),
              open('C0011-sorders%s%s.json' % (_os.environ.get('OUTSUF', ''), L.H.SUF), 'w'), indent=1)
