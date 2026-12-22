"""G2 read of K_read: physical C^X8 contact (X8 = tr R^4 - (tr R^2)^2/4, per beta*kappa_seed)
on the lifts of four mu inputs and one gamma input, divided by the unit polarized seed."""
from fractions import Fraction as F
from itertools import permutations
import random
import g2common as g
import insertion_map as im

SIGN_MV = g.perm_sign([g.dual(a) for a in range(11)])   # form -> multivector orientation

def curvature(Hfull, p):
    """Riemann 2-form matrix R^a_b (dict of form dicts) of g = eta + H (H raised, both entries),
    linearized, d -> p (raised momentum).  R_abcd = 1/2(p_b p_c h_ad + p_a p_d h_bc - p_a p_c h_bd - p_b p_d h_ac)."""
    h = {}
    for (a, b), v in Hfull.items(): h[(g.dual(a), g.dual(b))] = v      # lowered
    pl = {g.dual(a): v for a, v in p.items()}                           # lowered momentum
    ax = range(11)
    def hh(a, b): return h.get((a, b), 0)
    def P(a): return pl.get(a, 0)
    M = {}
    for A in ax:              # raised first index a=A  <-> lowered index dual(A)
        a = g.dual(A)
        for b in ax:
            form = {}
            for c in ax:
                for d in range(c+1, 11):
                    r = F(1, 2)*(P(b)*P(c)*hh(a, d) + P(a)*P(d)*hh(b, c) - P(a)*P(c)*hh(b, d) - P(b)*P(d)*hh(a, c))
                    if r: form[(1 << c) | (1 << d)] = r
            if form: M[(A, b)] = form
    return M

def matmul(M, N):
    out = {}
    for (a, b), f1 in M.items():
        for (b2, c), f2 in N.items():
            if b2 != b: continue
            w = g.wedge(f1, f2)
            if w:
                cur = out.setdefault((a, c), {})
                for k, v in w.items(): cur[k] = cur.get(k, 0) + v
    return out

def trace(M):
    out = {}
    for (a, b), f in M.items():
        if a == b:
            for k, v in f.items(): out[k] = out.get(k, 0) + v
    return {k: v for k, v in out.items() if v}

def X8_pol(Rs):
    t4, tp = {}, {}
    for pi in permutations(range(4)):
        T = trace(matmul(matmul(matmul(Rs[pi[0]], Rs[pi[1]]), Rs[pi[2]]), Rs[pi[3]]))
        for k, v in T.items(): t4[k] = t4.get(k, 0) + v
        T2 = g.wedge(trace(matmul(Rs[pi[0]], Rs[pi[1]])), trace(matmul(Rs[pi[2]], Rs[pi[3]])))
        for k, v in T2.items(): tp[k] = tp.get(k, 0) + v
    return t4, tp

def read(hs, xs, masks, gpol={4: 1}, gmask=48):
    """hs: holomorphic momenta (axes 0-4); xs: mu polarizations as five-index dicts (f-axes);
    returns (physical read per beta kappa in multivector orientation, trace4 part, pair part)."""
    p5 = {}
    for h in hs:
        for a, v in h.items(): p5[a] = p5.get(a, 0) - v
    Rs = []
    for h, x, m in zip(hs, xs, masks):
        H, C = im.physical('m', h, x, m)
        assert not C
        Rs.append(curvature(H, h))
    H5, C5 = im.physical('g', {a: v for a, v in p5.items() if v}, gpol, gmask)
    assert not H5
    Cl = g.lower_multivector(C5)
    t4, tp = X8_pol(Rs)
    v4 = g.wedge(Cl, t4).get(g.TOP, 0) * SIGN_MV
    vp = g.wedge(Cl, tp).get(g.TOP, 0) * SIGN_MV
    return v4 - F(vp, 4), v4, -F(vp, 4)

def det(Mx):
    n = len(Mx); tot = 0
    for perm in permutations(range(n)):
        s = g.perm_sign(perm); pr = 1
        for i in range(n): pr *= Mx[i][perm[i]]
        tot += s*pr
    return tot

def seed(hs, xs, masks, gpol={4: 1}, gmask=48):
    """unit polarized one-form/four-vector seed: det(a,h1..h4) det(x_i.h_j) * ordered spectator sign
    (definition as stated in stage 7 §1 / CONVENTIONS; evaluated by G2)."""
    cols = [[gpol.get(i, 0) for i in range(5)]] + [[h.get(i, 0) for i in range(5)] for h in hs]
    d1 = det([[cols[j][i] for j in range(5)] for i in range(5)])
    Z = [[sum(x.get(a, 0)*h.get(a, 0) for a in range(5)) for h in hs] for x in xs]   # x (f-axis a) . h (e-axis a)
    d2 = det(Z)
    seq = []
    for m in list(masks) + [gmask]: seq += [i for i in range(6) if m >> i & 1]
    return d1*d2*g.perm_sign(seq), d1, d2, g.perm_sign(seq)

if __name__ == '__main__':
    E = lambda i: {i: 1}
    # stage-7 packet: sigma=(1234), x_i = f_sigma(i), spectator b_sigma(i), h_i=e_i
    sig = [1, 2, 3, 0]
    hs = [E(i) for i in range(4)]; xs = [{sig[i]: 1} for i in range(4)]; ms = [1 << sig[i] for i in range(4)]
    tot, v4, vp = read(hs, xs, ms); sd = seed(hs, xs, ms)
    print('4-cycle packet: physical', tot, '(tr4', v4, ', pair', vp, ')  seed', sd, '  K_read =', F(tot)/sd[0])
    # stage-8 packet sigma=(12)(34)
    sig = [1, 0, 3, 2]
    xs = [{sig[i]: 1} for i in range(4)]; ms = [1 << sig[i] for i in range(4)]
    tot, v4, vp = read(hs, xs, ms); sd = seed(hs, xs, ms)
    print('(12)(34) packet: physical', tot, '(tr4', v4, ', pair', vp, ')  seed', sd, '  K_read =', F(tot)/sd[0])
    # random off-diagonal Z with x_i = f_i basis, spectators b_i
    random.seed(7)
    for trial in range(3):
        Z = [[0 if i == j else random.randint(-3, 3) for j in range(4)] for i in range(4)]
        hs2 = [{i: Z[i][j] for i in range(4) if Z[i][j]} for j in range(4)]
        if any(not h for h in hs2): continue
        xs2 = [{i: 1} for i in range(4)]; ms2 = [1 << i for i in range(4)]
        tot, v4, vp = read(hs2, xs2, ms2); sd = seed(hs2, xs2, ms2)
        dz = det(Z)
        print('random Z', Z, 'detZ', dz, ' physical', tot, ' -8detZ^2', -8*dz*dz, ' seed', sd[0], ' ratio', (F(tot)/sd[0]) if sd[0] else None)
