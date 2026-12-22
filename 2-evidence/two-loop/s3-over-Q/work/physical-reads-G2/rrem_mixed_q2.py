"""FOLLOWUP-003: own Q2(H, I1Y) on the KC (Maxwell) and P (gravitino) rows, compared with R = I1 l2 - D I2.
Maxwell: S = -(1/48) sqrt(g) F_abcd F_efgh g^ae g^bf g^cg g^dh, F = dC (d -> p).  Gravitino (Michishita (2.4),(2.6)):
psi_m = Gamma_m Fslash xi/288*24/24 ... = (1/12) Gamma_m sum_mask F Gamma^[mask] - (1/4) sum_n (i_m F)[n] Gamma^[n],
with world gammas Gamma^a = E^a_alpha Gamma^alpha, Gamma_m = e^alpha_m Gamma_alpha, symmetric vielbein e = 1 + H/2,
xi = r*1, P = psi/r.  Linear parts calibrated against the primitive D (im.kinetic, im.matter_prime)."""
from fractions import Fraction as F
from itertools import permutations
from math import factorial
import g2common as g
import insertion_map as im
from rrem_mixed_rhs import rhs, Ylift

AX = range(11)
def lowform(C): return g.lower_multivector(C)
def dform(p, C): return g.wedge(g.vec(p), C)            # raised (p ^ C)
def pair(A, B):                                          # sum_m A_low[m] * raise(B_low)[m]
    Br = g.lower_multivector(B)
    return sum(v*Br.get(m, 0) for m, v in A.items())
def iota(a, A):                                          # interior with axis a on a lowered form
    out = {}
    for m, v in A.items():
        if m >> a & 1:
            s = (-1)**bin(m & ((1 << a)-1)).count('1'); out[m ^ (1 << a)] = out.get(m ^ (1 << a), 0) + s*v
    return out
def trH(H): return sum(H.get((a, g.dual(a)), 0) for a in AX)

def S2pol(C1, p1, C2, p2):
    F1 = lowform(dform(p1, C1)); F2 = lowform(dform(p2, C2))
    return -pair(F1, F2)
def S3pol(H, C1, p1, C2, p2):
    F1 = lowform(dform(p1, C1)); F2 = lowform(dform(p2, C2))
    t1 = 12*trH(H)*pair(F1, F2)
    t2 = 24*sum(v*pair(iota(a, F1), iota(e, F2)) for (a, e), v in H.items())
    return -F(1, 24)*(t1 - t2)

def keys3(): return [m for m in range(1 << 11) if bin(m).count('1') == 3]

# --- gamma operators to first order in H: op = {0: {axis:coef}, 1: {axis:coef}} acting as sum coef*gam(axis)
def g_up(a, H):     # Gamma^a world = gam(dual a) - 1/2 sum_b H^{ab} gam(b)
    return {0: {g.dual(a): 1}, 1: {b: -F(1, 2)*H.get((a, b), 0) for b in AX if H.get((a, b), 0)}}
def g_dn(m, H):     # Gamma_m world = gam(m) + 1/2 sum_al H^{al, dual m} gam(al)
    return {0: {m: 1}, 1: {al: F(1, 2)*H.get((al, g.dual(m)), 0) for al in AX if H.get((al, g.dual(m)), 0)}}
def apply_op(op, st):   # st = {order: spinor}
    out = {0: {}, 1: {}}
    for o1, comb in op.items():
        for o2, sp in st.items():
            if o1 + o2 > 1: continue
            for a, c in comb.items():
                for k, v in g.gam(a, sp).items(): out[o1+o2][k] = out[o1+o2].get(k, 0) + c*v
    return {o: {k: v for k, v in s.items() if v} for o, s in out.items()}
def antisym(ops, st):
    n = len(ops); out = {0: {}, 1: {}}
    for perm in permutations(range(n)):
        sg = g.perm_sign(perm); r = st
        for idx in reversed(perm): r = apply_op(ops[idx], r)
        for o in r:
            for k, v in r[o].items(): out[o][k] = out[o].get(k, 0) + F(sg, factorial(n))*v
    return out
def addto(acc, st, c):
    for o in st:
        for k, v in st[o].items(): acc[o][k] = acc[o].get(k, 0) + c*v

def flux_psi(Flow, H):
    """psi_m / r for all world m, to first order in H: returns {m: {0: spinor, 1: spinor}}"""
    one = {0: {0: 1}, 1: {}}
    slash = {0: {}, 1: {}}
    for mask, v in Flow.items():
        idx = [a for a in AX if mask >> a & 1]
        addto(slash, antisym([g_up(a, H) for a in idx], one), v)
    res = {}
    for m in AX:
        acc = {0: {}, 1: {}}
        addto(acc, apply_op(g_dn(m, H), slash), F(1, 12))
        for n, v in iota(m, Flow).items():
            idx = [a for a in AX if n >> a & 1]
            addto(acc, antisym([g_up(a, H) for a in idx], one), -F(1, 4)*v)
        res[m] = {o: {k: x for k, x in s.items() if x} for o, s in acc.items()}
    return res

def P_from_psi(psi, order, H=None, lam=0):
    """P^c = eta^{cm} psi_m  (c = dual m);  lam: add -lam * H^{cm} psi^(0)_m (frame lam=1/2, g-raising lam=1)"""
    out = {}
    for m, s in psi.items():
        for k, v in s.get(order, {}).items(): out[(g.dual(m), k)] = out.get((g.dual(m), k), 0) + v
    if lam and H:
        for (c, a), hv in H.items():     # H^{c a} psi_{dual(a)}^(0)  (psi_m with m=dual(a) lowered pairs H^{c a})
            for k, v in psi[g.dual(a)].get(0, {}).items():
                out[(c, k)] = out.get((c, k), 0) - lam*hv*v
    return {k: v for k, v in out.items() if v}


def kc_calibrate():
    import random
    random.seed(5); rats = set(); n = 0
    for trial in range(6):
        C = {sum(1 << a for a in random.sample(range(11), 3)): random.randint(1, 3)}
        q = {a: random.randint(-2, 2) for a in random.sample(range(11), 4)}; q = {a: v for a, v in q.items() if v}
        K = im.kinetic(q, {('C', m): v for m, v in C.items()})
        for key in keys3():
            mine = S2pol(C, q, {key: 1}, {a: -v for a, v in q.items()})
            ref = K.get(('KC', key), 0)
            if mine or ref:
                n += 1; rats.add(ref/mine if mine else 'ref-only')
    return rats, n
KR, KN = kc_calibrate()
print('KC calibration over', KN, 'nonzero entries: ratios', KR)
KCAL = F(next(iter(KR))).limit_denominator(1000) if len(KR) == 1 else None

packets = [(0, {1: 1}, {0: -1, 1: -1, 2: -1}), (1, {0: 1, 2: 1}, {1: -1, 3: -1}), (2, {0: 1, 1: 1}, {0: -1, 2: 2, 3: -1})]
C5 = {(1 << 4) | (1 << 9) | (1 << 10): 1}                     # e5 f5 t (raised), the C of I1 Y
for ix, h, p in packets:
    R, L, DI2 = rhs(ix, h, p)
    H = im.physical('m', h, {ix: 1}, 1 << ix)[0]
    Y = Ylift(p); assert {k for k in Y} == {('C', list(C5)[0]), ('u', 0)} and Y[('C', list(C5)[0])] == 1
    mp = {a: -v for a, v in {a: h.get(a, 0)+p.get(a, 0) for a in range(5)}.items() if v}
    # KC calibration: kinetic(p, C)[KC][key] vs S2pol(C at p, C_key at -p)
    sK = KCAL
    Q2KC = {('KC', key): sK*S3pol(H, C5, p, {key: 1}, mp) for key in keys3()}
    Q2KC = {k: v for k, v in Q2KC.items() if v}
    RKC = {k: v for k, v in R.items() if k[0] == 'KC'}
    # P calibration: sum_a p^a matter_prime(a, C)[P] vs own zeroth-order flux
    Flow = lowform(dform(p, C5))
    psi = flux_psi(Flow, H)
    P0 = P_from_psi(psi, 0)
    ref0 = {}
    for a, c in p.items():
        for (t, key), v in im.matter_prime(a, {('C', list(C5)[0]): 1}).items():
            if t == 'P': ref0[key] = ref0.get(key, 0) + c*v
    ref0 = {k: v for k, v in ref0.items() if v}
    ratP = {ref0[k]/P0[k] if P0.get(k) else None for k in set(P0) | set(ref0)}
    sP = ratP.pop() if len(ratP) == 1 else None
    RP = {k[1]: v for k, v in R.items() if k[0] == 'P'}
    print('packet x=f%d h=%s p=%s:  KC calibration ratio %s;  P0 calibration ratio %s' % (ix+1, h, p, sK, sP))
    print('   KC: own Q2', Q2KC, '  R', RKC, '  equal:', Q2KC == RKC)
    for lam in (0, F(1, 2), 1):
        P1 = {k: sP*v for k, v in P_from_psi(psi, 1, H, lam).items()} if sP else {}
        print('   P rows, lam=%s: equal to R: %s   (own %d entries, R %d)' % (lam, P1 == RP, len(P1), len(RP)))
        if lam == F(1, 2) and P1 != RP:
            print('      own', P1); print('      R  ', RP)
