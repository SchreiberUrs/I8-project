"""(ii) partial: P (spin-current) rows of stage-8 eq. (2) for two metric packets.
psi_m = 1/4 w_m^a_b G_a G^b xi, xi = r*1, P^c = eta^{cm} psi_m / r, symmetric vielbein e_{ar} = eta_{ar} + H_{ar}/2,
w_m^a_b = e^a_r (d_m E_b^r + Gamma^r_ms E_b^s).  Linear part calibrated against im.matter_prime."""
from fractions import Fraction as F
import g2common as g
import insertion_map as im
import read_E as RE
ML, contract = RE.ML, RE.contract
AX = range(11)

def spin_P(waves):
    hs, ps = RE.setup(waves)            # lowered H, lowered momenta
    n = len(hs)
    H = ML({1 << i: dict(h) for i, h in enumerate(hs)})
    X = ML({m: {(g.dual(a), r): v for (a, r), v in t.items()} for m, t in H.d.items()})   # X^a_r
    mm = lambda k1, k2: [((k1[0], k2[1]), 1)] if k1[1] == k2[0] else []
    I = ML({0: {(a, a): 1 for a in AX}})
    eup = I + X.scale(F(1, 2))                                   # e^a_r
    X2 = contract(X, X, mm)
    Einv = I + X.scale(F(-1, 2)) + X2.scale(F(1, 4))             # N[r][b] = E_b^r  (matrix inverse of eup, X symmetric-type)
    # check inverse
    chk = contract(eup, Einv, mm)
    assert all(v == (1 if k[0] == k[1] else 0) for m, t in chk.d.items() if m in (0,) for k, v in t.items())
    # metric g_rs = e_ar eta^ab e_bs = (eup^T eta_low eup): g = eta + H + H eta^-1 H /4
    eta_low = {(a, g.dual(a)): 1 for a in AX}
    elow = ML({m: {(g.dual(a), r): v for (a, r), v in t.items()} for m, t in eup.d.items()})  # e_{a r}
    gmet = contract(contract(ML({0: {(a, a): 1 for a in AX}}).__class__({m: {(k[1], k[0]): v for k, v in t.items()} for m, t in elow.d.items()}),
                             ML({0: {(a, g.dual(a)): 1 for a in AX}}), mm), elow, mm)
    delta = ML({m: t for m, t in gmet.d.items() if m}); 
    # inverse metric to 2nd order: g^-1 = eta - eta d eta + eta d eta d eta
    Xg = ML({m: {(g.dual(a), b): v for (a, b), v in t.items()} for m, t in delta.d.items()})
    Xg2 = contract(Xg, Xg, mm)
    to_up = lambda Y: ML({m: {(a, g.dual(b)): v for (a, b), v in t.items()} for m, t in Y.d.items()})
    Ginv = ML({0: {(a, g.dual(a)): 1 for a in AX}}) + to_up(Xg).scale(-1) + to_up(Xg2)
    dg = ML({m: {(c, a, b): pc*v for (a, b), v in t.items() for c, pc in RE.mom(ps, m).items()} for m, t in delta.d.items()})
    Gl = {}
    for m, t in dg.d.items():
        acc = {}
        for (c, a, b), v in t.items():
            for key, s in (((a, c, b), 1), ((a, b, c), 1), ((c, a, b), -1)):
                acc[key] = acc.get(key, 0) + F(s, 2)*v
        Gl[m] = acc
    Gam = contract(Ginv, ML(Gl), lambda k1, k2: [((k1[0], k2[1], k2[2]), 1)] if k1[1] == k2[0] else [])   # Gamma^r_ms
    # nabla_m E_b^r : (m, r, b)
    dE = ML({mk: {(c, r, b): pc*v for (r, b), v in t.items() for c, pc in RE.mom(ps, mk).items()} for mk, t in Einv.d.items() if mk})
    GE = contract(Gam, Einv, lambda k1, k2: [((k1[1], k1[0], k2[1]), 1)] if k1[2] == k2[0] else [])          # Gamma^r_{m s} E_b^s -> (m,r,b)
    nab = dE + GE
    w = contract(eup, nab, lambda k1, k2: [((k2[0], k1[0], k2[2]), 1)] if k1[1] == k2[1] else [])            # w_m^a_b : (m,a,b)
    # psi_m = 1/4 w_m^a_b G_a G^b 1 ; G^b = gam(dual(b))
    out = {}
    for mk, t in w.d.items():
        acc = {}
        for (m, a, b), v in t.items():
            sp = g.gam(a, g.gam(g.dual(b), {0: 1}))
            for s, c in sp.items():
                key = (g.dual(m), s)                           # P^c with c = dual(m) (eta raise)
                acc[key] = acc.get(key, 0) + F(1, 4)*v*c
        out[mk] = {k: v for k, v in acc.items() if v}
    return out

# calibration of the linear part against the insertion map's linear SUSY map on H
def lin_im(Hfull, p):
    st = {('H', k): v for k, v in Hfull.items() if k[0] <= k[1]}
    tot = {}
    for a, c in p.items():
        for (t, key), v in im.matter_prime(a, st).items():
            if t == 'P': tot[key] = tot.get(key, 0) + c*v
    return {k: v for k, v in tot.items() if v}
h = {1: 1}; Hu = im.physical('m', h, {0: 1}, 1)[0]
mine = spin_P([(Hu, h)]).get(1, {}); ref = lin_im(Hu, h)
rat = {ref[k]/mine[k] if mine.get(k) else None for k in set(mine) | set(ref)}
print('linear calibration: mine', mine, ' im', ref, ' ratio', rat)
s = rat.pop() if len(rat) == 1 else None
cases = [((0, {1: 1}), (1, {0: 1, 2: 1})), ((2, {0: 1, 1: 1}), (3, {2: 1, 0: -1})), ((0, {2: 1, 3: 1}), (2, {0: 1, 1: 2}))]
for (ix, h), (iy, k) in cases:
    Hu = im.physical('m', h, {ix: 1}, 1 << ix)[0]; Hv = im.physical('m', k, {iy: 1}, 1 << iy)[0]
    q2 = spin_P([(Hu, h), (Hv, k)]).get(3, {})
    xk = k.get(ix, 0); yh = h.get(iy, 0)
    br = {}
    br[iy] = br.get(iy, 0) + xk; br[ix] = br.get(ix, 0) - yh; br = {a: c for a, c in br.items() if c}
    hk = {a: h.get(a, 0) + k.get(a, 0) for a in set(h) | set(k)}; hk = {a: c for a, c in hk.items() if c}
    sgn = 1 if ix < iy else -1
    lift = im.include('m', hk, br, (1 << ix) | (1 << iy))
    pl = {kk[1]: sgn*v for kk, v in lift.items() if kk[0] == 'P'}
    q2s = {kk: s*v for kk, v in q2.items()} if s is not None else q2
    print('packet', (ix, h), (iy, k), ' Q2[P] (calibrated)', q2s, ' I1 l2[P]', pl, ' equal:', q2s == pl)
