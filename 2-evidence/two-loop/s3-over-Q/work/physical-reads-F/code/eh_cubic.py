"""Own multilinear expansion of sqrt(-g) R, g = eta + sum_k eps_k H_k e^{p_k.x}, d -> p (formal exponentials).
Returns the coefficient of eps_1...eps_n (fully polarized), n = number of waves (2 or 3)."""
import numpy as np
from fractions import Fraction as F
from fr_common import *

def mul(A, B, spec):
    """graded product of dicts {mask: array}, multilinear truncation (disjoint masks only)."""
    out = {}
    for s, a in A.items():
        for t, b in B.items():
            if s & t: continue
            r = np.einsum(spec, a, b)
            out[s | t] = out.get(s | t, 0) + r
    return out
def add(*terms):
    out = {}
    for c, A in terms:
        for s, a in A.items(): out[s] = out.get(s, 0) + c * a
    return out
def deriv(A, P, spec_extra):
    """partial_b acting on A (index b appended as given by spec), P[mask] = lowered momentum covector."""
    out = {}
    for s, a in A.items():
        out[s] = np.einsum(spec_extra, a, P[s])
    return out

def eh_density(waves):
    """waves: list of (p_raised vector, H_raised matrix). returns polarized value of sqrt(-g)R."""
    n = len(waves); full = (1 << n) - 1
    P = {}
    for s in range(1 << n):
        v = zeros(N)
        for k in range(n):
            if s >> k & 1: v = v + waves[k][0]
        P[s] = lower(v)
    h = {1 << k: ETA.dot(waves[k][1]).dot(ETA) for k in range(n)}   # lowered H_ab
    g = add((1, {0: ETA.copy()}), (1, h))
    # inverse metric: eta - eta h eta + eta h eta h eta - ...
    E = {0: ETA.copy()}
    term = E; ginv = dict(E); sign = 1
    for _ in range(n):
        term = mul(mul(term, h, 'ab,bc->ac'), E, 'ab,bc->ac'); sign = -sign
        ginv = add((1, ginv), (sign, term))
    # sqrt(det(1+M)), M = eta h  (mixed a^b)
    M = mul(E, h, 'ab,bc->ac')
    trM = {s: np.trace(a) for s, a in M.items()}
    M2 = mul(M, M, 'ab,bc->ac'); M3 = mul(M2, M, 'ab,bc->ac')
    trlog = add((1, trM), (F(-1, 2), {s: np.trace(a) for s, a in M2.items()}),
                (F(1, 3), {s: np.trace(a) for s, a in M3.items()}))
    x = {s: F(1, 2) * v for s, v in trlog.items()}
    # exp(x) truncated multilinear
    sq = {0: F(1)}; termx = {0: F(1)}
    for k in range(1, n + 1):
        termx = {**{}, **{ss: v for ss, v in _mulsc(termx, x).items()}}
        termx = {ss: v / k for ss, v in termx.items()}
        sq = _addsc(sq, termx)
    # Christoffel Gamma^a_{bc} = 1/2 g^{ad}(d_b g_dc + d_c g_db - d_d g_bc)
    dg = deriv(g, P, 'dc,b->dcb')          # dg[d,c,b] = d_b g_dc
    T = {s: (np.einsum('dcb->dbc', a) * 0 + 0) for s, a in dg.items()}
    low = {}
    for s, a in dg.items():
        # L_{dbc} = d_b g_dc + d_c g_db - d_d g_bc
        low[s] = np.einsum('dcb->dbc', a) + np.einsum('dbc->dbc', a) - np.einsum('bcd->dbc', a)
    Gam = mul(ginv, low, 'ad,dbc->abc'); Gam = {s: F(1, 2) * a for s, a in Gam.items()}
    dGam = deriv(Gam, P, 'adb,c->adbc')    # dGam[a,d,b,c] = d_c Gamma^a_{db}
    # R^a_{bcd} = d_c G^a_db - d_d G^a_cb + G^a_ce G^e_db - G^a_de G^e_cb ; Ricci R_bd = R^a_{bad}
    ric = add((1, {s: np.einsum('adba->bd', a) for s, a in dGam.items()}),   # d_a G^a_db
              (-1, {s: np.einsum('aabd->bd', a) for s, a in dGam.items()}))  # d_d G^a_ab
    GG1 = mul(Gam, Gam, 'aae,edb->bd')     # G^a_ae G^e_db
    GG2 = mul(Gam, Gam, 'ade,eab->bd')     # G^a_de G^e_ab
    ric = add((1, ric), (1, GG1), (-1, GG2))
    Rs = mul(ginv, ric, 'bd,bd->')
    L = _mulsc(sq, Rs)
    return L.get(full, F(0))

def _mulsc(A, B):
    out = {}
    for s, a in A.items():
        for t, b in B.items():
            if s & t: continue
            out[s | t] = out.get(s | t, 0) + a * b
    return out
def _addsc(A, B):
    out = dict(A)
    for s, b in B.items(): out[s] = out.get(s, 0) + b
    return out

if __name__ == '__main__':
    def outer(u, v): return np.outer(u, v)
    e = lambda i: vec({i - 1: 1}); f = lambda i: vec({4 + i: 1})
    # Einstein test (Gate A2 sec 7 / public App. B): momenta e1, e2, -e1-e2 ; metrics f2^2, e3^2, f3^2
    waves = [(e(1), outer(f(2), f(2))), (e(2), outer(e(3), e(3))), (-e(1) - e(2), outer(f(3), f(3)))]
    print('E (polarized cubic of sqrt(-g)R on Einstein test) =', eh_density(waves))
