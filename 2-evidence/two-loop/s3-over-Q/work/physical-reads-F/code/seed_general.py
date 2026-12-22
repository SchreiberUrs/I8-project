"""General-position check of the polarized seed normalization: random x_i in span(f1..f4), h_i in span(e1..e4)
with x_i.h_i = 0, spectator theta(x_i) = sum_k x_i^k b_k on leg i, gamma = e5 with b5 t (Y-leg).
Prediction (my orientation): contact = 8 * det(a,h1..h4) * det(x_i.h_j) * det(X) * (+1)."""
import random
import numpy as np
from fractions import Fraction as F
from fr_common import im
from forms import wedge, lower_form, top
from k_read import curvature, X8_polarized, plus
from robust_jk import Y_lift
def idet(M):
    import sympy as sp
    return int(sp.Matrix(M).det())
random.seed(23)
for trial in range(3):
    while True:
        hs = [[random.randint(-2, 2) for _ in range(4)] for _ in range(4)]
        xs = []
        for h in hs:
            # random x with x.h = 0 (eta(f_k,e_k)=1): pick 3 coords, solve the 4th where h_k != 0
            k0 = next((k for k in range(4) if h[k]), None)
            if k0 is None: break
            x = [random.randint(-2, 2) for _ in range(4)]; s = sum(x[k] * h[k] for k in range(4) if k != k0)
            if s % h[k0]: x = [v * h[k0] for v in x]; s = sum(x[k] * h[k] for k in range(4) if k != k0)
            x[k0] = -s // h[k0]; xs.append(x)
        if len(xs) == 4:
            Z = [[sum(xs[i][k] * hs[j][k] for k in range(4)) for j in range(4)] for i in range(4)]
            if idet(Z) and idet(xs) and idet(hs): break
    hd = [{k: v for k, v in enumerate(h) if v} for h in hs]
    p = {}
    for h in hd:
        for a, v in h.items(): p[a] = p.get(a, 0) - v
    p = {a: v for a, v in p.items() if v}
    lifts = []
    for i in range(4):
        L = plus(*[(xs[i][k], im.include('m', hd[i], {kk: F(v) for kk, v in enumerate(xs[i]) if v}, 1 << k)) for k in range(4) if xs[i][k]])
        assert set(t for t, _ in L) == {'H'}, L
        lifts.append(L)
    C = lower_form({k[1]: v for k, v in Y_lift(p).items() if k[0] == 'C'})
    Rs = [curvature(hd[i], {k[1]: v for k, v in lifts[i].items()}) for i in range(4)]
    X8, _ = X8_polarized(Rs)
    contact = top(wedge(C, X8))
    a_h = idet([[0, 0, 0, 0, 1]] + [h + [0] for h in hs])
    pred = 8 * a_h * idet(Z) * idet(xs)
    print('trial', trial, 'h', hs, 'x', xs, '| contact', contact, '| 8 det(a,h) det(Z) det(X) =', pred, '| ratio', contact / pred if pred else None, flush=True)
