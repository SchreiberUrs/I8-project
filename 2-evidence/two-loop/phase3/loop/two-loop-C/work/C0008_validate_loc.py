"""C8.2(b) (track C): the factorized evaluation of the localized channel against the full Wick-Pfaffian supertrace
(C0007_wick) on the actual 11D objects, term by term (fixed pattern and r-assignment), at one point of the line.
Engine side: the c-number chain  b(k0) V4 ... V0 [U-rows]  with fields as Gaussians + prefactor rows, every D-row with
its theta-part -1/2 v^T K(segment momentum) theta, STr over Lambda(C^32) by one bordered Pfaffian.
Factorized side: (-1)^{32*33/2} (-1)^{inv} det[pi-parts] * Itheta.  They must agree exactly.
"""
import os as _os, sys
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import json, time
import numpy as np
import C0007_wick as W
import C0008_localized as L
from C0004_bghost import P, inv

assert W.P == P


def field_items(st, j, lam, mode='leg'):
    if mode == 'leg':
        c, rows, M = st.leg32(j, lam)
        rows = list(rows)
    else:  # Lambda (vertex 0): (w.lam)^2 (y1.th)(y2.th)(y3.th) E(theta)
        c, rows, M = st.leg32(0, st.lam_star)
        wl = int(np.dot(st.w.astype(object), lam.astype(object)) % P)
        c = c * wl % P * wl % P
        rows = [yy % P for yy in st.y] + list(rows)
    its = [('G', M.tolist())] + [('L', [int(x) for x in r], [0] * 32) for r in rows]
    return c, its


def Dop_item(v, K):
    a = (-(np.array(v, dtype=object).dot(np.array(K, dtype=object))) * inv(2)) % P
    return ('L', [int(x) for x in a], [int(x) % P for x in v])


def engine_term(st, t, term):
    lam = st.lam(t)
    items = term['items']
    prop_order = [0, 4, 3, 2, 1]
    vert_order = [4, 3, 2, 1, 0]
    # momentum flowing into each operator: segment momenta.  b(k_i) acts on momentum k_i; inside V_j, the field
    # multiplication and the loop R act on: R on incoming k_j; field multiplies -> outgoing k_{j+1}.
    chain = []
    ctot = 1
    ri = 0
    pos_b = 0
    seq = []
    # rebuild positions: items list alternates b-item, F, [R1]
    vi = 0
    bi = 0
    for it in items:
        if it[0] in ('D', 'B1a'):
            seq.append(('b', prop_order[bi], it)); bi += 1
        elif it[0] == 'F':
            seq.append(('F', vert_order[vi], it)); vi += 1
        else:
            seq.append(('R', it[1], it))
    sigma = term['sigma']
    si = 0
    for kind, idx, it in seq:
        if kind == 'b':
            K = L.Kof(st.k_low[idx])
            if it[0] == 'D':
                chain.append(Dop_item(it[1], K))
            else:
                a = sigma[si]; si += 1
                chain.append(('PAIR', a, K))
        elif kind == 'F':
            if idx == 0:
                c, its = field_items(st, 0, lam, mode='Lambda')
            else:
                c, its = field_items(st, idx, lam)
            ctot = ctot * c % P
            chain += its
        else:
            a = sigma[si]; si += 1
            K = L.Kof(st.k_low[idx])                # loop R acts on incoming momentum k_j
            chain.append(Dop_item(term['w'][(idx, a)], K))
    Kc = L.Kof(st.k_low[0])
    tail = [Dop_item(u, Kc) for u in term['Ucols']]
    # expand the b1a pair: sum_X D_{e_X} D_{A[X,:]}
    pairs = [i for i, x in enumerate(chain) if x[0] == 'PAIR']
    if not pairs:
        return ctot * W.stra(32, chain + tail) % P
    i = pairs[0]
    _, a, K = chain[i]
    A = term['A1'][a]
    tot = 0
    for X in range(32):
        if not np.any(A[X] % P):
            continue
        ch = chain[:i] + [Dop_item(L.unit(X), K), Dop_item(A[X], K)] + chain[i + 1:]
        tot = (tot + W.stra(32, ch + tail)) % P
    return ctot * tot % P


if __name__ == '__main__':
    t0 = time.time()
    st = L.Setup(lbmode='generic')
    t = 5
    st.S(t, collect=True)
    I = st.itheta(t)
    terms = st.collected
    rng = np.random.default_rng(12)
    pick = [0, 37, 200, 298] + sorted(rng.choice(len(terms), 8, replace=False).tolist())
    res = []
    for k in pick:
        term = terms[k]
        fac = (-1 if term['inv'] else 1) * term['det'] % P * I % P          # (-1)^{32*33/2} = +1
        eng = engine_term(st, t, term)
        res.append(dict(term=k, has_pair=term['pair'] is not None, factorized=fac, engine=eng, agree=(fac == eng)))
        print(res[-1], round(time.time() - t0, 1), flush=True)
    print('agree', sum(r['agree'] for r in res), 'of', len(res), ' nonzero', sum(1 for r in res if r['engine']))
    json.dump(dict(prime=P, t=t, checks=res), open('C0008-validate-loc%s.json' % L.H.SUF, 'w'), indent=1)
