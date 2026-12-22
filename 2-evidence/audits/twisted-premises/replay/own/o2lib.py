import itertools, numpy as np, sys
sys.path.insert(0, "/home/claude/audit")
import e5
P = None
def setP(p):
    global P
    P = p
def det_rows(rows):   # rows: list of (N,5)
    return e5.det5(np.stack(rows, axis=-2))
def E4(hs, xs):       # hs, xs lists of 4 arrays (N,5): det(k_a . x_b)
    N = hs[0].shape[0]
    M = [[e5.dot(hs[a], xs[b]) for b in range(4)] for a in range(4)]
    out = np.zeros(N, dtype=np.int64)
    for perm in itertools.permutations(range(4)):
        s = e5._perm_sign(perm); t = np.ones(N, dtype=np.int64)
        for r_ in range(4): t = t * M[r_][perm[r_]] % e5.P
        out = (out + (t if s > 0 else e5.P - t)) % e5.P
    return out
def C2(hs, xs):
    T = lambda a, b: e5.dot(hs[a], xs[b]) * e5.dot(hs[b], xs[a]) % e5.P
    return (T(0,1)*T(2,3) + T(0,2)*T(1,3) + T(0,3)*T(1,2)) % e5.P
SC = {'c4': E4, 'c2^2': C2}
def first_order_value(kind, a, hs, xs):
    return det_rows([a] + hs) * SC[kind](hs, xs) % e5.P
def l_out(kind, hs, xs):
    """vector l with l.a = c(F_a; V1..V4)"""
    N = hs[0].shape[0]
    eye = np.eye(5, dtype=np.int64)
    s = SC[kind](hs, xs)
    out = np.zeros((N, 5), dtype=np.int64)
    for j in range(5):
        out[:, j] = det_rows([np.broadcast_to(eye[j], (N, 5))] + hs) * s % e5.P
    return out
def O2(kind1, kind2, pts):
    """pts: 8 legs, leg 0 form, legs 1..7 vectors."""
    h = pts['h']; p = pts['p']; N = h.shape[0]
    tot = np.zeros(N, dtype=np.int64)
    for I in itertools.combinations(range(1, 8), 4):
        J = [j for j in range(1, 8) if j not in I]
        sgn = e5._perm_sign([q - 1 for q in list(I) + J])
        hs = [h[:, i] for i in I]; xs = [p[:, i] for i in I]
        l = l_out(kind1, hs, xs); hl = sum(hs) % e5.P
        v = first_order_value(kind2, p[:, 0], [hl] + [h[:, j] for j in J], [l] + [p[:, j] for j in J])
        tot = (tot + (v if sgn > 0 else e5.P - v)) % e5.P
    return tot
