"""G2: polarized cubic of the stripped Einstein-Hilbert density sqrt(g) R on three metric waves,
g_ab = eta_ab + sum_i eps_i h_i,ab exp(p_i.x), d -> p (lowered), coefficient of eps1 eps2 eps3.
Own multilinear expansion; no project code used except im.physical for the lifted metrics."""
from fractions import Fraction as F
from itertools import product
import g2common as g
import insertion_map as im

AX = range(11)
ETA = {(a, g.dual(a)): 1 for a in AX}          # lowered metric eta_ab (same matrix for eta^ab)

def madd(A, B, c=1):
    out = dict(A)
    for k, v in B.items():
        out[k] = out.get(k, 0) + c*v
        if not out[k]: del out[k]
    return out

class ML:
    """multilinear series: dict subset-mask -> sparse tensor dict"""
    def __init__(s, d=None): s.d = d or {}
    def __add__(s, o):
        out = dict(s.d)
        for m, t in o.d.items(): out[m] = madd(out.get(m, {}), t)
        return ML({m: t for m, t in out.items() if t})
    def scale(s, c): return ML({m: {k: c*v for k, v in t.items()} for m, t in s.d.items()})

def contract(A, B, rule, NFULL=7):
    """product of two ML series; rule(kA,kB) -> list of (kout, coeff) for tensor indices"""
    out = {}
    for m1, t1 in A.d.items():
        for m2, t2 in B.d.items():
            if m1 & m2: continue
            acc = out.setdefault(m1 | m2, {})
            for k1, v1 in t1.items():
                for k2, v2 in t2.items():
                    for ko, c in rule(k1, k2):
                        acc[ko] = acc.get(ko, 0) + c*v1*v2
    return ML({m: {k: v for k, v in t.items() if v} for m, t in out.items() if any(t.values())})

def setup(waves):
    """waves: list of (H raised full dict, p raised dict)."""
    hs, ps = [], []
    for H, p in waves:
        hs.append({(g.dual(a), g.dual(b)): v for (a, b), v in H.items()})
        ps.append({g.dual(a): v for a, v in p.items()})
    return hs, ps

def mom(ps, m):
    out = {}
    for i, p in enumerate(ps):
        if m >> i & 1:
            for a, v in p.items(): out[a] = out.get(a, 0) + v
    return out

def einstein_cubic(waves):
    hs, ps = setup(waves)
    n = len(hs); FULL = (1 << n) - 1
    delta = ML({1 << i: dict(h) for i, h in enumerate(hs)})          # g_ab - eta_ab
    # inverse metric: g^ab = eta - eta d eta + eta d eta d eta - ...
    def raise2(T):  # eta^{ac} T_cd eta^{db}
        return {(g.dual(c), g.dual(d)): v for (c, d), v in T.items()}
    X = ML({m: {(g.dual(a), b): v for (a, b), v in t.items()} for m, t in delta.d.items()})  # X^a_b = eta^ac d_cb
    matmul = lambda k1, k2: [((k1[0], k2[1]), 1)] if k1[1] == k2[0] else []
    X2 = contract(X, X, matmul); X3 = contract(X2, X, matmul)
    def tr(Y): return ML({m: {(): sum(v for (a, b), v in t.items() if a == b)} for m, t in Y.d.items()})
    trlog = tr(X) + tr(X2).scale(F(-1, 2)) + tr(X3).scale(F(1, 3))
    scal = lambda k1, k2: [((), 1)]
    y2 = contract(trlog, trlog, scal); y3 = contract(y2, trlog, scal)
    half = trlog.scale(F(1, 2))
    sqrtg = ML({0: {(): 1}}) + half + contract(half, half, scal).scale(F(1, 2)) + contract(contract(half, half, scal), half, scal).scale(F(1, 6))
    # g^ab (raised both): eta^ab - X^a_c eta^cb + X^2 ... ; Ginv = (1 - X + X^2 - X^3) eta^{-1}
    def to_up(Y): return ML({m: {(a, g.dual(b)): v for (a, b), v in t.items()} for m, t in Y.d.items()})
    Ginv = ML({0: {(a, g.dual(a)): 1 for a in AX}}) + to_up(X).scale(-1) + to_up(X2) + to_up(X3).scale(-1)
    # derivative of metric: dg[m] (c,a,b) = P_m,c * delta_ab
    dg = ML({m: {(c, a, b): pc*v for (a, b), v in t.items() for c, pc in mom(ps, m).items()} for m, t in delta.d.items()})
    # Gamma_{d bc} lowered = 1/2 (d_b g_dc + d_c g_db - d_d g_bc)
    Gl = {}
    for m, t in dg.d.items():
        acc = {}
        for (c, a, b), v in t.items():     # v = d_c g_ab
            # contributes to (d=a, b'=c, c'=b): d_b' g_d c'  ;  (d=a, b'=b, c'=c): d_c' g_d b'  ; (d=c,b'=a,c'=b): -d_d g_b'c'
            for key, s in (((a, c, b), 1), ((a, b, c), 1), ((c, a, b), -1)):
                acc[key] = acc.get(key, 0) + F(s, 2)*v
        Gl[m] = {k: v for k, v in acc.items() if v}
    Gl = ML(Gl)
    up1 = lambda k1, k2: [((k1[0], k2[1], k2[2]), 1)] if k1[1] == k2[0] else []
    Gam = contract(Ginv, Gl, up1)              # Gamma^a_bc
    # d_e Gamma^a_bc
    dGam = ML({m: {(e, a, b, c): pe*v for (a, b, c), v in t.items() for e, pe in mom(ps, m).items()} for m, t in Gam.d.items()})
    # Ricci R_bc = d_a Gamma^a_bc - d_c Gamma^a_ab + Gamma^a_ad Gamma^d_bc - Gamma^a_cd Gamma^d_ab
    ric = {}
    for m, t in dGam.d.items():
        acc = ric.setdefault(m, {})
        for (e, a, b, c), v in t.items():
            if e == a: acc[(b, c)] = acc.get((b, c), 0) + v
            if e == c and a == b: pass
        for (e, a, b, c), v in t.items():
            # -d_c Gamma^a_ab : index pattern (e=c, a, a, b) -> R_{b c}
            if a == b: acc[(c, e)] = acc.get((c, e), 0) - v
    R1 = ML({m: {k: v for k, v in t.items() if v} for m, t in ric.items()})
    q1 = lambda k1, k2: [((k1[1], k1[2], k2[2]), 1)] if k1[0] == k1[1] and k1[2] == k2[0] and False else []
    # Gamma^a_ad Gamma^d_bc
    def r_a(k1, k2):
        a, a2, d = k1
        if a == a2 and d == k2[0]: return [((k2[1], k2[2]), 1)]
        return []
    def r_b(k1, k2):   # Gamma^a_cd Gamma^d_ab -> R_bc  : k1=(a,c,d), k2=(d,a,b)
        a, c, d = k1
        if k2[0] == d and k2[1] == a: return [((k2[2], c), -1)]
        return []
    Ric = R1 + contract(Gam, Gam, r_a) + contract(Gam, Gam, r_b)
    Rs = contract(Ginv, Ric, lambda k1, k2: [((), 1)] if k1 == k2 else [])
    L = contract(sqrtg, Rs, scal)
    return L.d.get(FULL, {}).get((), 0), L

if __name__ == '__main__':
    w1 = im.physical('m', {0: 1}, {1: F(-1, 2)}, 2)
    w3 = im.physical('m', {0: -1, 1: -1}, {2: F(-1, 2)}, 4)
    print('lift H1 (mu=-1/2 f2, b2) =', w1[0], '; lift H3 =', w3[0])
    H1 = w1[0]; H3 = w3[0]
    H2 = {(2, 2): 1}                      # e3 (x) e3 raised, both entries
    E, L = einstein_cubic([(H1, {0: 1}), (H2, {1: 1}), (H3, {0: -1, 1: -1})])
    print('Einstein cubic (sqrt g R, coefficient of eps1 eps2 eps3) E =', E)
    # controls: quadratic part on two opposite waves gives the kinetic form (should vanish on shell)
    Eq, Lq = einstein_cubic([(H1, {0: 1}), ({(6, 6): 1}, {0: -1})])
    print('quadratic control on f2f2 at e1 vs f2f2 at -e1 :', Eq)
    # a non-null control: two waves, check a known number: h=e3 e3 at momentum p, h'=f3 f3 at -p, p=e1+f1
    Eq2, _ = einstein_cubic([({(2, 2): 1}, {0: 1, 5: 1}), ({(7, 7): 1}, {0: -1, 5: -1})])
    print('quadratic control e3e3 / f3f3, p=e1+f1 (p^2=2):', Eq2)
