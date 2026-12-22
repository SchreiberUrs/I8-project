"""
pert.py -- multilinear ("perturbiner") evaluation of local Lagrangians on plane waves, exact.

A field is a series  sum_S T_S exp(i k_S x)  over subsets S of the external legs (bitmasks), with k_S the sum of the
momenta in S and every leg appearing at most once.  The coefficient of the full set in a Lagrangian density is the
cubic (n-linear) vertex contracted with the external waves.  A derivative d_mu multiplies T_S by k_{S,mu}: the
factors of i are dropped, so a density with nd derivatives gives the vertex up to the common factor i^nd.
Tensors are numpy object arrays of Fractions.  Index positions are the caller's responsibility; the flat metric is
lib5d.G in the basis (l1, l2, l1*, l2*, e).
"""
from fractions import Fraction as Fr
import itertools
import numpy as np
from lib5d import G, GINV, perm_sign

GA = np.array(G, dtype=object)
GIA = np.array(GINV, dtype=object)


class Ser:
    def __init__(self, d=None):
        self.d = {}
        for k, v in (d or {}).items():
            v = np.array(v, dtype=object)
            if np.any(v != 0):
                self.d[k] = v

    def __add__(self, o):
        r = dict(self.d)
        for k, v in o.d.items():
            r[k] = r[k] + v if k in r else v
        return Ser(r)

    def __sub__(self, o):
        return self + o.scale(-1)

    def scale(self, c):
        return Ser({k: v * c for k, v in self.d.items()})

    def get(self, mask):
        return self.d.get(mask)


def ein(spec, *sers, maxmask=None):
    """einsum over series; subsets must be disjoint"""
    out = {}
    def rec(i, mask, arrs):
        if i == len(sers):
            val = np.einsum(spec, *arrs)
            out[mask] = out[mask] + val if mask in out else val
            return
        for m, a in sers[i].d.items():
            if m & mask:
                continue
            rec(i + 1, mask | m, arrs + [a])
    rec(0, 0, [])
    return Ser(out)


def const(arr):
    return Ser({0: np.array(arr, dtype=object)})


class Kin:
    """momenta (upper index) of the legs; derivative operator"""
    def __init__(self, moms):
        self.n = len(moms)
        self.klow = {}
        for mask in range(1 << self.n):
            k = [Fr(0)] * 5
            for i in range(self.n):
                if mask >> i & 1:
                    k = [a + b for a, b in zip(k, moms[i])]
            self.klow[mask] = np.array([k[2], k[3], k[0], k[1], k[4]], dtype=object)      # lowered with G

    def d(self, T):
        """d_mu T : new first index (lower)"""
        out = {}
        for m, a in T.d.items():
            out[m] = np.multiply.outer(self.klow[m], a)
        return Ser(out)


def geometry(kin, hser):
    """metric g = G + h (h lower indices).  Returns dict with g_up, sqrtg, Gamma^r_{mn}, Riemann R_{abcd} (all lower,
       R_{abcd} = g_{ae} R^e_{bcd},  R^r_{smn} = d_m Gamma^r_{ns} - d_n Gamma^r_{ms} + Gamma^r_{ml} Gamma^l_{ns} - Gamma^r_{nl} Gamma^l_{ms}),
       Ricci R_{sn} = R^m_{smn}, scalar R."""
    n = kin.n
    g = const(GA) + hser
    X = ein("ab,bc->ac", const(GIA), hser)                    # X^a_c = G^{ab} h_bc
    gup = const(GIA)
    term = const(GIA)
    for order in range(1, n + 1):
        term = ein("ab,bc->ac", X, term).scale(-1)            # (-X)^order G^{-1}
        gup = gup + term
    # sqrt(g)/sqrt(G): exp( 1/2 tr log(1+X) )
    trs = []
    Xp = X
    for order in range(1, n + 1):
        trs.append(ein("aa->", Xp).scale(Fr((-1) ** (order + 1), 2 * order)))
        Xp = ein("ab,bc->ac", Xp, X)
    L = trs[0]
    for t in trs[1:]:
        L = L + t
    sq = const(Fr(1))
    Lp = const(Fr(1))
    fact = 1
    for order in range(1, n + 1):
        Lp = ein(",->", Lp, L)
        fact *= order
        sq = sq + Lp.scale(Fr(1, fact))
    dg = kin.d(g)                                             # dg[m,a,b] = d_m g_ab
    Glow = (ein("mab->amb", dg) + ein("mab->abm", dg) - dg).scale(Fr(1, 2))    # Gamma_{a,mb}: [a,m,b] = 1/2(d_m g_ab + d_b g_am - d_a g_mb)
    Gam = ein("ra,amb->rmb", gup, Glow)                       # Gamma^r_{mb}
    dGam = kin.d(Gam)                                         # [m, r, n, s] = d_m Gamma^r_{ns}
    Riem_up = ein("mrns->rsmn", dGam) - ein("nrms->rsmn", dGam) + ein("rml,lns->rsmn", Gam, Gam) - ein("rnl,lms->rsmn", Gam, Gam)
    Riem = ein("ae,ebcd->abcd", g, Riem_up)
    Ric = ein("msmn->sn", Riem_up)
    R = ein("sn,sn->", gup, Ric)
    return dict(g=g, gup=gup, sqrtg=sq, Gam=Gam, Riem=Riem, Riem_up=Riem_up, Ric=Ric, R=R)


def eps_symbol():
    E = np.zeros((5,) * 5, dtype=object)
    E[...] = Fr(0)
    for p in itertools.permutations(range(5)):
        E[p] = Fr(perm_sign(p))
    return E


EPS = eps_symbol()
