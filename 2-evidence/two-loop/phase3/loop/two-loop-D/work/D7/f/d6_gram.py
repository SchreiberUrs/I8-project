"""
Track D, INSTR-D-0006: interpolation directly in the O(8)-Gram variables.
The two-loop numerators depend on the spectator components only through c11 = l1s.l1s, c12 = l1s.l2s, c22 = l2s.l2s
(O(8) invariance, checked in D4/D5 by spectator_to_gram).  So the stored polynomial in
   (u1, u2, x11, x12, x21, x22, c11, c12, c22),   total original degree |alpha| + 2|beta| <= d,
is interpolated directly on the weighted lower set {(alpha, beta): |alpha| + 2|beta| <= d} (7330 points at d = 8 instead of
24310 on the 9-variable simplex; 1732 at d = 6 instead of 5005; 300 at d = 4 instead of 715).
Nodes: explicit axes 0, 1, 2, ...;  c11: 1, 4, 9, 16, 25 (squares, so s = 1..5 is a root);  c12: 0, 1, 2, ...;  c22: 0, 1, 2, ...
Realisation mod p (p = 1 mod 4, i = sqrt(-1)):  s = sqrt(c11) in {1..5}, t1 = c12/s, r = c22 - t1^2, t2 = (r+1)/2, t3 = i (r-1)/2,
so that s^2 = c11, s t1 = c12, t1^2 + t2^2 + t3^2 = c22 (l2 spectators in e3, e4, e5).
Interpolation: Newton divided differences axis by axis on the lower set, then Newton -> monomial basis per axis (exact mod p).
Run (self-test): python3 -B d6_gram.py  -- reproduces stored D5 [P1P1] Gram polynomials exactly on chosen graphs.
"""
import numpy as np, sympy as sp
NE, NC = 6, 3
def nodes(axis, k):
    if axis < NE: return k
    if axis == NE: return (k + 1)**2
    return k
def gram_set(d):
    out = []
    def rec(prefix, budget, ax):
        if ax == NE + NC: out.append(tuple(prefix)); return
        w = 1 if ax < NE else 2
        for t in range(budget//w + 1): rec(prefix + [t], budget - w*t, ax + 1)
    rec([], d, 0)
    return out
def realize(pts_idx, p):
    """multi-indices (B, 9) -> realisation points (B, 10) mod p"""
    ip = int(sp.sqrt_mod(-1, p)); inv2 = pow(2, -1, p)
    out = np.zeros((len(pts_idx), 10), dtype=np.int64)
    for r, m in enumerate(pts_idx):
        m = [int(x) for x in m]
        for a in range(NE): out[r, a] = nodes(a, m[a])
        s = m[NE] + 1; c12 = nodes(NE + 1, m[NE + 1]); c22 = nodes(NE + 2, m[NE + 2])
        t1 = c12*pow(s, -1, p) % p; rr = (c22 - t1*t1) % p
        out[r, 6] = s; out[r, 7] = t1; out[r, 8] = (rr + 1)*inv2 % p; out[r, 9] = ip*((rr - 1)*inv2 % p) % p
    return out
def axis_len(m, ax, d):
    """number of nodes along axis ax on the line through m (m[ax] ignored)"""
    used = sum(m[a] for a in range(NE) if a != ax) + 2*sum(m[a] for a in range(NE, NE + NC) if a != ax)
    rem = d - used
    return rem if ax < NE else rem//2
def interpolate_gram(vals, d, p):
    """vals: dict multi-index -> value mod p on gram_set(d); returns dict monomial exponent (9-tuple) -> coeff mod p.
    Pass 1: divided differences along every axis (tensor Newton coefficients on the lower set);
    pass 2: Newton -> monomial along every axis (N_i(t) = prod_{k<i} (t - z_k))."""
    f = dict(vals)
    Z = [[nodes(ax, k) % p for k in range(d + 1)] for ax in range(NE + NC)]
    for ax in range(NE + NC):
        z = Z[ax]
        for base in [q for q in f if q[ax] == 0]:
            L = axis_len(base, ax, d)
            line = [f[base[:ax] + (t,) + base[ax+1:]] for t in range(L + 1)]
            for lev in range(1, L + 1):
                for i in range(L, lev - 1, -1):
                    line[i] = (line[i] - line[i-1])*pow((z[i] - z[i-lev]) % p, -1, p) % p
            for t in range(L + 1): f[base[:ax] + (t,) + base[ax+1:]] = line[t]
    NB = []
    for ax in range(NE + NC):
        z = Z[ax]; Ns = [[1]]
        for i in range(d): Ni = Ns[-1]; Ns.append([((Ni[n-1] if n > 0 else 0) - z[i]*(Ni[n] if n < len(Ni) else 0)) % p for n in range(len(Ni) + 1)])
        NB.append(Ns)
    for ax in range(NE + NC):
        Ns = NB[ax]
        for base in [q for q in f if q[ax] == 0]:
            L = axis_len(base, ax, d)
            line = [f[base[:ax] + (t,) + base[ax+1:]] for t in range(L + 1)]
            mono = [0]*(L + 1)
            for i in range(L + 1):
                if line[i]:
                    for n, cn in enumerate(Ns[i]): mono[n] = (mono[n] + line[i]*cn) % p
            for t in range(L + 1): f[base[:ax] + (t,) + base[ax+1:]] = mono[t]
    return {m: v for m, v in f.items() if v}
if __name__ == '__main__':
    import json, sys, time
    exec(open('d6_core.py').read())
    H, ms = case_H2('gauge1'); P = 1048573; G = Grav(P, H, ms)
    d5 = json.load(open('d5_numer_p1p1_gauge1.json'))['graphs']
    print('lower-set sizes:', {d: len(gram_set(d)) for d in (4, 6, 8)})
    ok = True
    for key in ['x|y|None', 'x|A|None', 'A|B|None', 'C|C|(2, 1)']:
        s1, s2, o = key.split('|'); g = (s1, s2, None if o == 'None' else tuple(int(x) for x in o.strip('()').split(',')))
        d = degree(build(g)[0]); idx = gram_set(d); t0 = time.time()
        pts = realize(idx, P)
        vals = np.concatenate([fast_p1p1(G, g, pts[i:i+256]) for i in range(0, len(pts), 256)])
        poly = interpolate_gram({m: int(v) for m, v in zip(idx, vals)}, d, P)
        stored = {tuple(m): int(c) % P for m, c in d5[key]['poly']}
        stored = {m: v for m, v in stored.items() if v}
        same = (poly == stored); ok &= same
        print(key, 'deg', d, 'points', len(idx), 'Gram interpolation == stored D5 polynomial (mod p):', same, '%.0fs' % (time.time() - t0), flush=True)
    print('ALL AGREE' if ok else 'MISMATCH')
