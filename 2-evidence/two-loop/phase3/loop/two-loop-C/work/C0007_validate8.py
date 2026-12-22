"""C7.1(c) (track C): the Wick-Pfaffian supertrace engine on the actual 11D objects, against brute force.

On the q-vacuum sector of A's frame the D-sector is the Clifford module Lambda(thetat^1..8): Q acts as the linear
operator d(lambda) = sum_j(-lambda_{e_j} thetat^j + kappa_j lambda_{f_j} d/dthetat^j), the D's as thetat (e-directions)
and d/dthetat (f-directions), and the class phi(lambda) is a pure spinor c l(thetat) exp(B(thetat)) (REPORT-C-0006).
Chains of fields phi(lambda_i) (multiplication) and linear operators (d(lambda), D_v) at independent cone points:
STr over Lambda(C^8) by brute force (256 x 256 matrices) and by the engine (C0007_wick) from the Gaussian forms.
Also: the Q Ward identity STr([d, X]) = 0 (supercommutator) on such chains.
"""
import os as _os, sys
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import json
import numpy as np
import C0006_halfsusy11 as H
from C0006_vacclass import cone_points
import C0006_pure as PU
import C0007_wick as W

P = W.P
assert P == H.P
n = 8


def gauss8(G):
    """G (dense, Lambda(C^8), mask basis) pure spinor -> (c, l, B) with G = c l(theta) exp(sum_{i<j} B_ij theta^i theta^j)."""
    from C0006_pfaff import Gr, gauss_form
    g = Gr(8)
    c, ls, M, ok = gauss_form(g, G)
    assert ok
    return c, ls, M


def field_ops(c, ls, M):
    ops = [('G', M)]
    for l in ls:
        ops.append(('L', list(l), [0] * n))
    return c, ops


def dop(lam):
    """d(lambda) as ('L', alpha, beta) on thetat."""
    alpha = [(-int(lam[H.EI[j]])) % P for j in range(n)]
    beta = [H.KAP[j] * int(lam[H.FI[j]]) % P for j in range(n)]
    return ('L', alpha, beta)


def brute64(n, chain, th, de):
    D = 1 << n
    I = np.eye(D, dtype=np.int64)
    O = I.copy()
    for o in chain:
        if o[0] == 'G':
            M = o[1]
            E = I.copy()
            for i in range(n):
                for j in range(i + 1, n):
                    if M[i][j] % P:
                        E = E.dot((I + (M[i][j] % P) * th[i].dot(th[j])) % P) % P
            O = O.dot(E) % P
        else:
            L = np.zeros((D, D), dtype=np.int64)
            for a in range(n):
                L = (L + (int(o[1][a]) % P) * th[a] + (int(o[2][a]) % P) * de[a]) % P
            O = O.dot(L) % P
    par = np.array([(-1) ** bin(x).count('1') for x in range(D)], dtype=np.int64)
    return int(np.sum(par * np.diag(O)) % P)


if __name__ == '__main__':
    d = json.load(open('C0006-phi%s.json' % H.SUF))
    terms = [((tuple(S), tuple(m)), c) for S, m, c in d['phi']]
    pts = cone_points(8, 31415)
    fields = []
    for lam in pts[:4]:
        G = PU.G_at(terms, lam)
        fields.append(field_ops(*gauss8(G)))
    th, de = W.brute_ops(n)
    th = [t.astype(np.int64) for t in th]; de = [x.astype(np.int64) for x in de]
    rng = np.random.default_rng(3)
    res = []
    for trial in range(14):
        # random chain: 2-3 fields, 2-6 linear operators (d at random cone points, random D_v)
        nf = 2 * int(rng.integers(1, 3)); nl = 8 + 2 * int(rng.integers(0, 3))
        items = ['F'] * nf + ['L'] * nl
        rng.shuffle(items)
        chain, coef = [], 1
        fi = 0
        for it in items:
            if it == 'F':
                c, ops = fields[fi % 4]; fi += 1
                coef = coef * c % P
                chain += ops
            else:
                if rng.integers(0, 2):
                    chain.append(dop(pts[4 + int(rng.integers(0, 4))]))
                else:
                    chain.append(('L', [int(x) for x in rng.integers(0, P, n)], [int(x) for x in rng.integers(0, P, n)]))
        b = brute64(n, chain, th, de) * coef % P
        e = W.stra(n, chain) * coef % P
        res.append(dict(chain_len=len(chain), brute=b, engine=e, agree=(b == e)))
    # Q Ward identity: STr(d X) + (-1)^{|X|+1}... for odd d and X of parity |X|: STr(d X) = (-1)^{|X|} STr(X d)
    ward = []
    for trial in range(6):
        c1, o1 = fields[trial % 4]; c2, o2 = fields[(trial + 1) % 4]
        Lv = ('L', [int(x) for x in rng.integers(0, P, n)], [int(x) for x in rng.integers(0, P, n)])
        extra = [('L', [int(x) for x in rng.integers(0, P, n)], [int(x) for x in rng.integers(0, P, n)]) for _ in range(6)]
        X = o1 + [Lv] + extra[:3] + o2 + extra[3:] + [dop(pts[5]), dop(pts[7])]
        parX = sum(1 for o in X if o[0] == 'L') % 2
        dq = dop(pts[6])
        left = W.stra(n, [dq] + X)
        right = W.stra(n, X + [dq])
        sgn = -1 if parX else 1
        ward.append(dict(left=left, right=right, holds=(left - sgn * right) % P == 0, nonzero=left != 0))
    print('chains', sum(r['agree'] for r in res), '/', len(res), 'nonzero', sum(1 for r in res if r['brute']))
    print('Q-supercommutator identity', sum(w['holds'] for w in ward), '/', len(ward), 'nonzero', sum(w['nonzero'] for w in ward))
    json.dump(dict(prime=P, chains=res, q_supercommutator=ward), open('C0007-validate8%s.json' % H.SUF, 'w'), indent=1)
