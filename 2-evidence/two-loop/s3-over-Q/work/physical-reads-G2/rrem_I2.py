"""FOLLOWUP-001 (ii), partial: KH (Einstein-current) rows of eq. (2) of stage 8 for two metric packets.
Q2(I1u, I1v)[KH] = polarized -G^(2)(H_u, H_v) (lowered, KH convention (1+[c!=d])), compared with I1 l2(u,v)[KH],
l2 = vector bracket [x,y] = (x.k)y - (y.h)x with spectator theta(x)^theta(y).  Own Einstein expansion (read_E.ML)."""
from fractions import Fraction as F
import g2common as g
import insertion_map as im
import read_E as RE

def einstein_bilinear(waves):
    hs, ps = RE.setup(waves)
    delta = RE.ML({1 << i: dict(h) for i, h in enumerate(hs)})
    X = RE.ML({m: {(g.dual(a), b): v for (a, b), v in t.items()} for m, t in delta.d.items()})
    mm = lambda k1, k2: [((k1[0], k2[1]), 1)] if k1[1] == k2[0] else []
    X2 = RE.contract(X, X, mm)
    to_up = lambda Y: RE.ML({m: {(a, g.dual(b)): v for (a, b), v in t.items()} for m, t in Y.d.items()})
    Ginv = RE.ML({0: {(a, g.dual(a)): 1 for a in range(11)}}) + to_up(X).scale(-1) + to_up(X2)
    dg = RE.ML({m: {(c, a, b): pc*v for (a, b), v in t.items() for c, pc in RE.mom(ps, m).items()} for m, t in delta.d.items()})
    Gl = {}
    for m, t in dg.d.items():
        acc = {}
        for (c, a, b), v in t.items():
            for key, s in (((a, c, b), 1), ((a, b, c), 1), ((c, a, b), -1)):
                acc[key] = acc.get(key, 0) + F(s, 2)*v
        Gl[m] = {k: v for k, v in acc.items() if v}
    Gam = RE.contract(Ginv, RE.ML(Gl), lambda k1, k2: [((k1[0], k2[1], k2[2]), 1)] if k1[1] == k2[0] else [])
    dGam = RE.ML({m: {(e, a, b, c): pe*v for (a, b, c), v in t.items() for e, pe in RE.mom(ps, m).items()} for m, t in Gam.d.items()})
    ric = {}
    for m, t in dGam.d.items():
        acc = ric.setdefault(m, {})
        for (e, a, b, c), v in t.items():
            if e == a: acc[(b, c)] = acc.get((b, c), 0) + v
            if a == b: acc[(c, e)] = acc.get((c, e), 0) - v
    def r_a(k1, k2):
        a, a2, d = k1
        return [((k2[1], k2[2]), 1)] if a == a2 and d == k2[0] else []
    def r_b(k1, k2):
        a, c, d = k1
        return [((k2[2], c), -1)] if k2[0] == d and k2[1] == a else []
    Ric = RE.ML({m: {k: v for k, v in t.items() if v} for m, t in ric.items()}) + RE.contract(Gam, Gam, r_a) + RE.contract(Gam, Gam, r_b)
    Rs = RE.contract(Ginv, Ric, lambda k1, k2: [((), 1)] if k1 == k2 else [])
    gfull = RE.ML({0: dict(RE.ETA)}) + delta
    gR = RE.contract(gfull, Rs, lambda k1, k2: [(k1, 1)])
    Gt = Ric + gR.scale(F(-1, 2))
    return Gt.d.get(3, {}), Gt.d.get(1, {}), Gt.d.get(2, {})

def KH_from_lowered(T):
    out = {}
    for (c, d), v in T.items():
        if c <= d:
            out[(c, d)] = out.get((c, d), 0) + (1 + (c != d))*(-v)
    return {k: v for k, v in out.items() if v}

cases = [((0, {1: 1}), (1, {0: 1, 2: 1})),        # x=f1 @ e2 ; y=f2 @ e1+e3
         ((2, {0: 1, 1: 1}), (3, {2: 1, 0: -1})), # x=f3 @ e1+e2 ; y=f4 @ e3-e1
         ((0, {2: 1, 3: 1}), (2, {0: 1, 1: 2}))]  # x=f1 @ e3+e4 ; y=f3 @ e1+2e2
for (ix, h), (iy, k) in cases:
    Hu = im.physical('m', h, {ix: 1}, 1 << ix)[0]; Hv = im.physical('m', k, {iy: 1}, 1 << iy)[0]
    G2, G1u, G1v = einstein_bilinear([(Hu, h), (Hv, k)])
    assert not G1u and not G1v, 'packets not on shell'
    q2 = KH_from_lowered(G2)
    x = {5+ix: 1}; y = {5+iy: 1}
    xk = sum(c*k.get(a-5, 0) for a, c in x.items()); yh = sum(c*h.get(a-5, 0) for a, c in y.items())
    br = {}
    for a, c in y.items(): br[a-5] = br.get(a-5, 0) + xk*c
    for a, c in x.items(): br[a-5] = br.get(a-5, 0) - yh*c
    br = {a: c for a, c in br.items() if c}
    hk = {a: h.get(a, 0) + k.get(a, 0) for a in set(h) | set(k)}; hk = {a: c for a, c in hk.items() if c}
    mask = (1 << ix) | (1 << iy); sgn = 1 if ix < iy else -1          # theta(x)^theta(y) = sgn * b_min b_max
    lift = im.include('m', hk, br, mask)
    kh = {kk[1]: sgn*v for kk, v in lift.items() if kk[0] == 'KH'}
    pr = {kk[1]: v for kk, v in lift.items() if kk[0] == 'P'}
    keys = set(q2) | set(kh)
    ratio = {q2.get(kk, 0)/kh[kk] if kh.get(kk) else None for kk in keys}
    print('x=f%d@%s y=f%d@%s  [x,y]=%s  Q2[KH] entries %d, I1 l2[KH] entries %d, ratios %s, P entries in lift %d'
          % (ix+1, h, iy+1, k, br, len(q2), len(kh), ratio, len(pr)))
