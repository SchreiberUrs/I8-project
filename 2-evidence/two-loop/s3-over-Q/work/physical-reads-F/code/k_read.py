"""K_read: own linearized curvature, polarized C^X8 with X8 = tr R^4 - (tr R^2)^2/4, on the stage-7/8 packets."""
from fractions import Fraction as F
from itertools import permutations
import sys
from fr_common import im, dual, perm_sign
from forms import wedge, lower_form, covector, top, ids
def plus(*terms):
    out = {}
    for c, d in terms:
        for k, v in d.items(): out[k] = out.get(k, 0) + c * v
    return {k: v for k, v in out.items() if v}
def H_lowered(Hraised):
    """insertion_map independent raised entries -> full lowered H_ab dict."""
    full = {}
    for (a, b), v in Hraised.items():
        full[(a, b)] = full.get((a, b), 0) + F(v)
        if a != b: full[(b, a)] = full.get((b, a), 0) + F(v)
    return {(dual(a), dual(b)): v for (a, b), v in full.items()}
def curvature(p_raised, Hraised):
    """matrix of 2-forms R^a_b (a raised, b lowered), R^a_{bcd} = p_c Gam^a_{db} - p_d Gam^a_{cb}."""
    p = {dual(a): F(v) for a, v in p_raised.items() if v}      # lowered momentum p_c
    Hl = H_lowered(Hraised)
    def Hd(a, b): return Hl.get((a, b), 0)
    Gam = {}
    for a in range(11):
        d = dual(a)   # eta^{ad} nonzero only for d = dual(a)
        for b in range(11):
            for c in range(11):
                v = F(1, 2) * (p.get(b, 0) * Hd(d, c) + p.get(c, 0) * Hd(d, b) - p.get(d, 0) * Hd(b, c))
                if v: Gam[(a, b, c)] = v
    R = {}
    for (a, d, b), v in Gam.items():       # Gamma^a_{db}
        for c in range(11):                # + p_c Gam^a_{db}  -> component (c,d)
            if p.get(c, 0) and c != d:
                m = (1 << c) | (1 << d); s = 1 if c < d else -1
                R.setdefault((a, b), {}); R[(a, b)][m] = R[(a, b)].get(m, 0) + s * p[c] * v
        # - p_d Gam^a_{cb}: handled symmetrically by the same loop (antisymmetry in c,d of the 2-form)
    # the loop above implements p_c Gam^a_{db} dx^c dx^d summed over ordered (c,d); the second term
    # -p_d Gam^a_{cb} dx^c dx^d equals the first after relabelling c<->d, so the 2-form is twice ... fix below
    out = {}
    for k, f in R.items():
        g = {m: 2 * v / 2 for m, v in f.items() if v}      # R = (1/2) R_{cd} dx^c dx^d = sum_{c,d} p_c Gam_d dx^c dx^d
        if g: out[k] = g
    return out
def mat_mul(A, B):
    out = {}
    for (a, b), f in A.items():
        for (bb, c), g in B.items():
            if b != bb: continue
            w = wedge(f, g)
            if w:
                cur = out.get((a, c), {})
                for m, v in w.items(): cur[m] = cur.get(m, 0) + v
                out[(a, c)] = {m: v for m, v in cur.items() if v}
    return {k: v for k, v in out.items() if v}
def mat_tr(A):
    out = {}
    for (a, b), f in A.items():
        if a == b:
            for m, v in f.items(): out[m] = out.get(m, 0) + v
    return {m: v for m, v in out.items() if v}
def X8_polarized(Rs):
    tot = {}
    for s in permutations(range(4)):
        t4 = mat_tr(mat_mul(mat_mul(mat_mul(Rs[s[0]], Rs[s[1]]), Rs[s[2]]), Rs[s[3]]))
        t22 = wedge(mat_tr(mat_mul(Rs[s[0]], Rs[s[1]])), mat_tr(mat_mul(Rs[s[2]], Rs[s[3]])))
        for m, v in t4.items(): tot[m] = tot.get(m, 0) + v
        for m, v in t22.items(): tot[m] = tot.get(m, 0) - F(1, 4) * v
    return {m: v for m, v in tot.items() if v}, None
def run(sigma, label):
    hs = [{i: 1} for i in range(4)]; h5 = {i: -1 for i in range(4)}
    lifts = [im.include('m', hs[i], {sigma[i]: 1}, 1 << sigma[i]) for i in range(4)]
    for L in lifts: assert set(k[0] for k in L) == {'H'}, L
    terms = [(1, im.include('g', h5, {4: 1}, 48))]
    for j in range(4):
        pj = h5.get(j, 0)
        if pj: terms.append((4 * (-1) ** (j + 1) * pj, im.include('m', h5, {4: 1}, 15 ^ (1 << j))))
    terms.append((F(-1, 2), im.include('n', h5, F(1), 0)))
    IY = plus(*terms)
    assert set(k[0] for k in IY) <= {'C', 'u'}, IY
    C = lower_form({k[1]: v for k, v in IY.items() if k[0] == 'C'})
    Rs = [curvature(hs[i], {k[1]: v for k, v in lifts[i].items()}) for i in range(4)]
    X8, _ = X8_polarized(Rs)
    read = top(wedge(C, X8))
    # unit seed: det(a,h1..h4) det(x_i.h_j) and spectator order (b_sigma(1..4), b5, t)
    rows = [[0, 0, 0, 0, 1]] + [[1 if k == i else 0 for k in range(5)] for i in range(4)]
    import numpy as np
    d1 = round(np.linalg.det(np.array(rows, dtype=float)))
    Z = [[1 if sigma[i] == j else 0 for j in range(4)] for i in range(4)]   # x_i.h_j = eta(f_sigma(i), e_j)
    d2 = round(np.linalg.det(np.array(Z, dtype=float)))
    spec = perm_sign([sigma[i] for i in range(4)] + [4, 5])
    seed = d1 * d2 * spec
    print(label, ': C^X8 read (lowered forms, coordinate orientation) per beta*kappa_seed =', read,
          '| seed det(a,h)=%d det(Z)=%d spectator=%+d -> seed=%+d' % (d1, d2, spec, seed), '| K_read =', read / seed)
    return read, seed
if __name__ == '__main__':
    run([1, 2, 3, 0], 'sigma=(1234)')
    run([1, 0, 3, 2], 'sigma=(12)(34)')
