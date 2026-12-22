"""Packet-independence of G_unit: for new (mu,mu,gamma) packets find the pure-metric representative of the gamma
lift by exact solve [D(p) | metric columns] z = I gamma, then G_unit = EH cubic / (BF kernel * spectator sign)."""
import sys
from fractions import Fraction as F
from itertools import combinations_with_replacement
import numpy as np
from fr_common import im, perm_sign, vec, zeros, N
from dmatrix import full_basis
from dmatrix import reduce as red
from eh_cubic import eh_density
def Hmat(Hd):
    M = zeros(N, N)
    for (a, b), v in Hd.items():
        M[a, b] += F(v)
        if a != b: M[b, a] += F(v)
    return M
def metric_rep(h, gpol, mask):
    B = full_basis(); idx = {k: i for i, k in enumerate(B)}
    cols = []
    for key in B:
        out = im.differential(h, {key: F(1)}); cols.append(({idx[k]: F(v) for k, v in out.items() if v}, ('D', key)))
    mets = [(a, b) for a in range(N) for b in range(a, N)]
    for ab in mets: cols.append(({idx[('H', ab)]: F(1)}, ('H', ab)))
    piv = {}
    for j, (c, lab) in enumerate(cols):
        v, comb = red(c, {j: F(1)}, piv)
        if v: piv[min(v)] = (v, comb)
    L = im.include('g', h, gpol, mask)
    t, comb = red({idx[k]: F(v) for k, v in L.items()}, {}, piv)
    assert not t, 'gamma lift not in span'
    Hd = {}
    for j, x in comb.items():
        lab = cols[j][1]
        if lab[0] == 'H': Hd[lab[1]] = -x
    return Hd
def bf_kernel(mA, mB, p, g):
    return sum(mA.get(i, 0) * mB.get(j, 0) * (p.get(i, 0) * g.get(j, 0) - p.get(j, 0) * g.get(i, 0)) for i in range(5) for j in range(5))
def packet(hA, mA, sA, hB, mB, sB, gpol):
    hC = {a: -hA.get(a, 0) - hB.get(a, 0) for a in range(5)}; hC = {a: v for a, v in hC.items() if v}
    sC = 63 ^ sA ^ sB
    LA = im.include('m', hA, mA, sA); LB = im.include('m', hB, mB, sB)
    assert set(k[0] for k in LA) == {'H'} and set(k[0] for k in LB) == {'H'}
    HC = metric_rep(hC, gpol, sC)
    waves = [(vec(hA), Hmat({k[1]: v for k, v in LA.items()})), (vec(hC), Hmat(HC)), (vec(hB), Hmat({k[1]: v for k, v in LB.items()}))]
    E = eh_density(waves)
    ker = bf_kernel(mA, mB, hC, gpol)
    seq = [i for m in (sA, sB, sC) for i in range(6) if m >> i & 1]
    sg = perm_sign(seq)
    print('packet hA=%s mA=%s hB=%s mB=%s gamma=%s: metric rep %s | E=%s kernel=%s spect=%+d -> G_unit=%s'
          % (hA, mA, hB, mB, gpol, HC, E, ker, sg, E / (ker * sg) if ker else None), flush=True)
which = int(sys.argv[1])
if which == 0: packet({0: 1}, {1: 1}, 2, {0: -1, 1: -1}, {2: 1}, 4, {2: 1})        # stage-7 control, unit amplitudes
if which == 1: packet({0: 1}, {1: 1}, 2, {1: 1}, {0: 1}, 1, {0: 1})                # new packet
if which == 2: packet({2: 1}, {3: 1}, 8, {3: 1}, {2: 1}, 4, {2: 1})               # new packet, other directions
