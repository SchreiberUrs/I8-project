"""
Track D, INSTR-D-0004 (D4.1). Exact two-loop massless propagator integrals of the kite family
   F(a1..a5) = int int 1/(D1^a1 D2^a2 D3^a3 D4^a4 D5^a5),
   D1 = l1^2, D2 = (l1+k)^2, D3 = l2^2, D4 = (l2+k)^2, D5 = (l1-l2)^2,   k^2 = 1, D = 2h (Euclidean, measure d^D l / pi^(D/2)),
for integer indices of any sign, at a fixed rational eps (D = 11 - 2 eps), in exact rational arithmetic.
Results are dicts {Gamma-class: Fraction}; a Gamma-class is an exponent vector of Gamma(j h), j = -3..3, so
every value is  sum_class  coefficient(eps) * prod_j Gamma(j h)^e_j  with rational coefficient.
Method:
  * triangle rule (IBP, l1 . d/dl1 on the triangle 1,2,5) while all a_i >= 1:
        (D - 2 a5 - a1 - a2) F = a1 [F(1+,5-) - F(1+,3-)] + a2 [F(2+,5-) - F(2+,4-)];
  * a5 <= 0: factorised; (l1.l2)^m by the transverse angular average in D-1 dimensions;
  * a3 <= 0 or a4 <= 0: integrate l2 first (one-loop tensor bubble with external q = l1 or l1+k, exact), then a
    one-loop integral with a non-integer index;  a1 <= 0 or a2 <= 0: by the symmetry F(a1,a2,a3,a4,a5) = F(a3,a4,a1,a2,a5).
  One-loop: G(a,b) = Gamma(h-a)Gamma(h-b)Gamma(a+b-h)/(Gamma(a)Gamma(b)Gamma(2h-a-b)) (q^2)^(h-a-b); indices a = n + j h.
"""
from fractions import Fraction as Fr
from functools import lru_cache
from math import comb, factorial
import itertools
JS = range(-3, 4)
class Ctx:
    def __init__(self, eps):
        self.eps = eps if not isinstance(eps, (int, str)) else Fr(eps); self.h = Fr(11, 2) - self.eps; self.D = 2*self.h
        self.Fcache = {}
    def val(self, n, j): return n + j*self.h
    # Gamma(n + j h) = Gamma(j h) * poch(j h, n)   (n may be negative); returns (rational, j) or raises for poles (j = 0)
    def gam(self, n, j):
        if j == 0:
            if n <= 0: return None                       # pole
            return (Fr(factorial(n - 1)), None)
        x = j*self.h; r = Fr(1)
        if n >= 0:
            for i in range(n): r *= (x + i)
        else:
            for i in range(n, 0): r /= (x + i)
        return (r, j)
    def G(self, a, b):
        """one-loop massless bubble with indices a = (n, j), b = (n, j); returns ({class: coef}, (n, j) of the q^2 power)"""
        num = [(self.h - 0, None)]
        terms = [((-a[0], 1 - a[1]), +1), ((-b[0], 1 - b[1]), +1), ((a[0] + b[0], a[1] + b[1] - 1), +1),
                 ((a[0], a[1]), -1), ((b[0], b[1]), -1), ((-a[0] - b[0], 2 - a[1] - b[1]), -1)]
        coef = Fr(1); expo = [0]*7
        for (n, j), s in terms:
            g = self.gam(n, j)
            if g is None:
                if s == -1: return {}, None              # 1/Gamma(pole) = 0: scaleless / vanishing
                raise ZeroDivisionError('pole in numerator Gamma(%d + %d h)' % (n, j))
            r, jj = g
            coef = coef*r if s == 1 else coef/r
            if jj is not None: expo[jj + 3] += s
        power = (-a[0] - b[0], 1 - a[1] - b[1])          # (q^2)^(h - a - b)
        return {tuple(expo): coef}, power
def dmul(A, B):
    out = {}
    for ka, va in A.items():
        for kb, vb in B.items():
            kk = tuple(x + y for x, y in zip(ka, kb)); out[kk] = out.get(kk, 0) + va*vb
    return {k_: v for k_, v in out.items() if v}
def dadd(A, B, c=1):
    out = dict(A)
    for kb, vb in B.items():
        out[kb] = out.get(kb, 0) + c*vb
        if out[kb] == 0: del out[kb]
    return out
def dscale(A, c): return {k_: v*c for k_, v in A.items() if v*c}
def bubble_k(ctx, a, b, poly):
    """int d l  sum_{(p,q)} c_pq (l.k)^p (l^2)^q / ((l^2)^a ((l+k)^2)^b),  k^2 = 1; a, b = (n, j). Returns {class: coef}."""
    out = {}
    for (p, q), c in poly.items():
        # (l.k)^p = ((l+k)^2 - l^2 - 1)^p / 2^p
        for i in range(p + 1):
            for j in range(p - i + 1):
                r = p - i - j
                mult = Fr(factorial(p), factorial(i)*factorial(j)*factorial(r)) * (-1)**(j + r) / Fr(2**p)
                g, _ = ctx.G((a[0] - q - j, a[1]), (b[0] - i, b[1]))      # (l+k)^2i (l^2)^(q+j)
                if g: out = dadd(out, g, c*mult)
    return out
def kappa(ctx, r, dim):
    """E[(u.v)^r] for unit vectors, v fixed, u uniform in 'dim' dimensions: (r-1)!!/(dim (dim+2) ... (dim+r-2)), r even"""
    if r % 2: return Fr(0)
    num = Fr(1)
    for i in range(1, r, 2): num *= i
    den = Fr(1)
    for i in range(r//2): den *= (dim + 2*i)
    return num/den
def poly_mul(A, B):
    out = {}
    for ka, va in A.items():
        for kb, vb in B.items():
            kk = tuple(x + y for x, y in zip(ka, kb)); out[kk] = out.get(kk, 0) + va*vb
    return {k_: v for k_, v in out.items() if v}
def poly_pow(A, n, nvar):
    out = {tuple([0]*nvar): Fr(1)}
    for _ in range(n): out = poly_mul(out, A)
    return out
def F(ctx, a):
    a = tuple(a)
    if a in ctx.Fcache: return ctx.Fcache[a]
    a1, a2, a3, a4, a5 = a
    if a5 <= 0: res = factorised(ctx, a)
    elif a3 <= 0 or a4 <= 0: res = nested(ctx, a)
    elif a1 <= 0 or a2 <= 0: res = F(ctx, (a3, a4, a1, a2, a5))
    else:
        pref = ctx.D - 2*a5 - a1 - a2
        res = {}
        res = dadd(res, F(ctx, (a1 + 1, a2, a3, a4, a5 - 1)), Fr(a1)/pref)
        res = dadd(res, F(ctx, (a1 + 1, a2, a3 - 1, a4, a5)), -Fr(a1)/pref)
        res = dadd(res, F(ctx, (a1, a2 + 1, a3, a4, a5 - 1)), Fr(a2)/pref)
        res = dadd(res, F(ctx, (a1, a2 + 1, a3, a4 - 1, a5)), -Fr(a2)/pref)
    ctx.Fcache[a] = res
    return res
def factorised(ctx, a):
    """a5 <= 0: numerator D5^n = (l1^2 + l2^2 - 2 l1.l2)^n; (l1.l2)^m = (u1 u2 + l1p.l2p)^m with transverse average in D-1 dims"""
    a1, a2, a3, a4, a5 = a; n = -a5
    # polynomial in (u1, L1, u2, L2) with L = l^2: build (L1 + L2 - 2 l1.l2)^n, l1.l2 -> u1 u2 + w, w^r -> kappa_r (L1-u1^2)^(r/2) (L2-u2^2)^(r/2)
    out = {}
    for i in range(n + 1):
        for j in range(n - i + 1):
            m = n - i - j
            c0 = Fr(factorial(n), factorial(i)*factorial(j)*factorial(m)) * (-2)**m
            for r in range(0, m + 1, 2):
                c1 = c0*comb(m, r)*kappa(ctx, r, ctx.D - 1)
                if c1 == 0: continue
                # loop 1 polynomial: L1^i u1^(m-r) (L1 - u1^2)^(r/2); loop 2: L2^j u2^(m-r) (L2 - u2^2)^(r/2)
                def loop_poly(Lpow):
                    P = {}
                    for t in range(r//2 + 1):
                        cc = comb(r//2, t)*(-1)**t
                        key = (m - r + 2*t, Lpow + r//2 - t)          # (u-power, L-power)
                        P[key] = P.get(key, 0) + cc
                    return P
                b1 = bubble_k(ctx, (a1, 0), (a2, 0), loop_poly(i))
                if not b1: continue
                b2 = bubble_k(ctx, (a3, 0), (a4, 0), loop_poly(j))
                if not b2: continue
                out = dadd(out, dmul(b1, b2), c1)
    return out
def inner_bubble(ctx, al, be, poly, sgn):
    """int d l2' N / ((l2'^2)^al ((l2' - q)^2)^be), N = sum c (l2'^2)^i (l2'.k)^m (k^2 = 1) with external q.
    Returns list of (classdict, qpow (n, j) of (q^2), m_qk power of (q.k)) after exact tensor reduction."""
    res = []
    for (i, m), c in poly.items():
        # (l.k)^m = sum_r C(m,r) ((l.q)(q.k)/q^2)^(m-r) (l^2 - (l.q)^2/q^2)^(r/2) (1 - (q.k)^2/q^2)^(r/2) kappa_r(D-1)
        for r in range(0, m + 1, 2):
            cr = c*comb(m, r)*kappa(ctx, r, ctx.D - 1)
            if cr == 0: continue
            s = r//2
            for t in range(s + 1):                         # (l^2 - (l.q)^2/q^2)^s = sum_t C(s,t) l^2^(s-t) (-(l.q)^2/q^2)^t
                for v in range(s + 1):                     # (1 - (q.k)^2/q^2)^s = sum_v C(s,v) (-(q.k)^2/q^2)^v
                    cc = cr*comb(s, t)*comb(s, v)*(-1)**(t + v)
                    lq = (m - r) + 2*t                      # power of (l.q)
                    lsq = i + (s - t)                       # power of l^2
                    qk = (m - r) + 2*v                      # power of (q.k)
                    qinv = (m - r) + t + v                  # power of 1/q^2
                    # (l.q)^lq = ((l^2 + q^2 - (l-q)^2)/2)^lq
                    for x in range(lq + 1):
                        for y in range(lq - x + 1):
                            z = lq - x - y                  # l^2^x q^2^y (-(l-q)^2)^z
                            cm = cc*Fr(factorial(lq), factorial(x)*factorial(y)*factorial(z))*(-1)**z/Fr(2**lq)
                            g, pw = ctx.G((al[0] - lsq - x, al[1]), (be[0] - z, be[1]))
                            if not g: continue
                            res.append((dscale(g, cm), (pw[0] + y - qinv, pw[1]), qk))
    return res
def nested(ctx, a):
    a1, a2, a3, a4, a5 = a
    if a4 <= 0:
        # l2 propagators: D3 = l2^2 (a3), D5 = (l2 - l1)^2 (a5); numerator D4^n4 = (l2^2 + 2 l2.k + 1)^n4; q = l1
        n4 = -a4; poly = {}
        for i in range(n4 + 1):
            for j in range(n4 - i + 1):
                cnt = Fr(factorial(n4), factorial(i)*factorial(j)*factorial(n4 - i - j))*2**j
                poly[(i, j)] = poly.get((i, j), 0) + cnt
        inner = inner_bubble(ctx, (a3, 0), (a5, 0), poly, +1)
        out = {}
        for g, qp, mqk in inner:
            # outer: int d l1 (l1^2)^qp (l1.k)^mqk / (D1^a1 D2^a2)  -> bubble_k with a = a1 - qp
            o = bubble_k(ctx, (a1 - qp[0], -qp[1]), (a2, 0), {(mqk, 0): Fr(1)})
            if o: out = dadd(out, dmul(g, o))
        return out
    # a3 <= 0 (a4 > 0): l2' = l2 + k: propagators (l2'^2)^a4, ((l2' - (l1+k))^2)^a5; numerator ((l2' - k)^2)^n3, q = l1 + k
    n3 = -a3; poly = {}
    for i in range(n3 + 1):
        for j in range(n3 - i + 1):
            cnt = Fr(factorial(n3), factorial(i)*factorial(j)*factorial(n3 - i - j))*(-2)**j
            poly[(i, j)] = poly.get((i, j), 0) + cnt
    inner = inner_bubble(ctx, (a4, 0), (a5, 0), poly, -1)
    out = {}
    for g, qp, mqk in inner:
        # outer: q = l1 + k: q^2 = D2, q.k = l1.k + 1 -> (l1.k + 1)^mqk ; int d l1 (D2)^qp (q.k)^mqk / (D1^a1 D2^a2)
        P = {}
        for t in range(mqk + 1): P[(t, 0)] = P.get((t, 0), 0) + comb(mqk, t)
        o = bubble_k(ctx, (a1, 0), (a2 - qp[0], -qp[1]), P)
        if o: out = dadd(out, dmul(g, o))
    return out
if __name__ == '__main__':
    import random, json, hashlib
    random.seed(7)
    ctx = Ctx(Fr(1, 13))
    checks = {}
    # (i) symmetries F(a) = F(a3,a4,a1,a2,a5) = F(a2,a1,a4,a3,a5) on triangle-rule paths
    ok = True; n = 0
    for _ in range(40):
        a = tuple(random.choice([1, 1, 1, 2, 0, -1]) for _ in range(5))
        if a[4] < 1: a = a[:4] + (1,)
        f0 = F(ctx, a); f1 = F(ctx, (a[2], a[3], a[0], a[1], a[4])); f2 = F(ctx, (a[1], a[0], a[3], a[2], a[4]))
        ok &= (f0 == f1 == f2); n += 1
    checks['symmetry'] = (ok, n)
    # (ii) a5 = 0 and a3 = 0: factorised vs nested
    ok = True
    for a in [(1, 1, 0, 1, 0), (2, 1, 0, 1, 0), (1, 1, 0, 2, 0), (1, 2, -1, 1, 0), (1, 1, 0, 1, -1)]:
        ok &= (factorised(ctx, a) == nested(ctx, a)) if a[4] <= 0 else True
    checks['factorised_vs_nested'] = ok
    # (iii) sunset F(1,0,0,1,1) vs nested formula G(1,1) G(1, 2-h) structure: just print class count
    s = F(ctx, (1, 0, 0, 1, 1)); kite = F(ctx, (1, 1, 1, 1, 1))
    checks['sunset_classes'] = len(s); checks['kite_classes'] = len(kite)
    print(checks)
    print('sunset', s); print('kite', kite)
