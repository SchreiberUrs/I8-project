"""Alternative read of the Einstein cubic from the Gamma-Gamma (Landau-Lifshitz 93.1) density
sqrt(-g) g^{ik}(G^m_il G^l_km - G^l_ik G^m_lm), which equals sqrt(-g)R up to a total derivative."""
import numpy as np
from fractions import Fraction as F
from fr_common import *
import eh_cubic as E
def gg_density(waves):
    n = len(waves); full = (1 << n) - 1
    P = {}
    for s in range(1 << n):
        v = zeros(N)
        for k in range(n):
            if s >> k & 1: v = v + waves[k][0]
        P[s] = lower(v)
    h = {1 << k: ETA.dot(waves[k][1]).dot(ETA) for k in range(n)}
    g = E.add((1, {0: ETA.copy()}), (1, h))
    Em = {0: ETA.copy()}; term = Em; ginv = dict(Em); sign = 1
    for _ in range(n):
        term = E.mul(E.mul(term, h, 'ab,bc->ac'), Em, 'ab,bc->ac'); sign = -sign
        ginv = E.add((1, ginv), (sign, term))
    M = E.mul(Em, h, 'ab,bc->ac')
    M2 = E.mul(M, M, 'ab,bc->ac'); M3 = E.mul(M2, M, 'ab,bc->ac')
    trlog = E.add((1, {s: np.trace(a) for s, a in M.items()}), (F(-1, 2), {s: np.trace(a) for s, a in M2.items()}),
                  (F(1, 3), {s: np.trace(a) for s, a in M3.items()}))
    x = {s: F(1, 2) * v for s, v in trlog.items()}
    sq = {0: F(1)}; tx = {0: F(1)}
    for k in range(1, n + 1):
        tx = {s: v / k for s, v in E._mulsc(tx, x).items()}; sq = E._addsc(sq, tx)
    dg = E.deriv(g, P, 'dc,b->dcb')
    low = {s: np.einsum('dcb->dbc', a) + a - np.einsum('bcd->dbc', a) for s, a in dg.items()}
    Gam = {s: F(1, 2) * a for s, a in E.mul(ginv, low, 'ad,dbc->abc').items()}
    t1 = E.mul(Gam, Gam, 'mil,lkm->ik'); t2 = E.mul(Gam, Gam, 'lik,mlm->ik')
    inner = E.add((1, t1), (-1, t2))
    val = E.mul(ginv, inner, 'ik,ik->')
    return E._mulsc(sq, val).get(full, F(0))
e = lambda i: vec({i - 1: 1}); f = lambda i: vec({4 + i: 1})
waves = [(e(1), np.outer(f(2), f(2))), (e(2), np.outer(e(3), e(3))), (-e(1) - e(2), np.outer(f(3), f(3)))]
print('Einstein test from Gamma-Gamma density:', gg_density(waves))
