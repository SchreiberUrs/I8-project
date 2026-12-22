"""
Track D, INSTR-D-0001, Route 1 calibration (exact arithmetic: Gaussian rationals, pi, log M).
4D Euclidean massive VVA triangle in the plane-Gram regulator (GR):
  strict 4D Clifford algebra; external momenta in the plane V = span(e1,e2);
  loop momentum l = l_par + l_perp; measure d^2 l_par d^r l_perp with r = N - 2eps, N = 2:
  perp angular averages are exactly 2-dimensional, only the perp radial measure is continued.
  Equivalently: weight |l_perp|^(-2eps) on a genuine 4D integral (shift-invariant along V).
Compared with 'iso': strict 4D algebra, isotropic 4D angular averages, D-dim radial measure
  (= weight |l|^(-2eps) with fixed routing; local and Lorentz covariant, not shift invariant).
Heavy-mass Taylor expansion in t (k -> t k): coefficients are exact.
Checks: vector WIs; axial WI q.T = -2M T_P (anomaly-free) in GR; anomalous in iso.
Run: python3 vva_gr.py   (prints results and SHA-256 of the canonical result string)
"""
import sympy as sp, hashlib, itertools
from sympy import I

# ---- gamma matrices (numeric, exact) ----
s = [sp.Matrix([[0,1],[1,0]]), sp.Matrix([[0,-I],[I,0]]), sp.Matrix([[1,0],[0,-1]])]
Z, E = sp.zeros(2), sp.eye(2)
def blk(a,b,c,d):
    m = sp.zeros(4); m[:2,:2]=a; m[:2,2:]=b; m[2:,:2]=c; m[2:,2:]=d; return m
g = [blk(Z,-I*si,I*si,Z) for si in s] + [blk(Z,E,E,Z)]
ONE = sp.eye(4)
for a in range(4):
    for b in range(4):
        assert (g[a]*g[b]+g[b]*g[a]).applyfunc(sp.expand) == 2*(1 if a==b else 0)*ONE
g5 = g[0]*g[1]*g[2]*g[3]
assert (g5*g5).applyfunc(sp.expand) == ONE
eps_tr = (g5*g[0]*g[1]*g[2]*g[3]).trace()   # tr(g5 g1 g2 g3 g4)
print('tr(g5 g1 g2 g3 g4) =', eps_tr)

l = sp.symbols('l1:5'); iL, t, a1, a2, b1, b2, M, eps = sp.symbols('iL t a1 a2 b1 b2 M epsilon')
GENS = (*l, iL, t, a1, a2, b1, b2, M)
def P(x): return sp.Poly(x, *GENS, domain='QQ_I')
k1 = [a1,a2,0,0]; k2 = [b1,b2,0,0]; q = [a1+b1, a2+b2, 0, 0]

# A propagator numerator -i pslash + M as list of (matrix_index or None for identity, coefficient poly)
def Snum(p):
    return [(i, P(-I*p[i])) for i in range(4) if p[i] != 0] + [(None, P(M))]
def lin(u, v, c=1): return [u[i] + c*v[i] for i in range(4)]
tk1 = [t*x for x in k1]; tk2 = [t*x for x in k2]; tq = lin(tk1, tk2)

def invden(p, order):
    x = P(sp.expand(2*sum(l[i]*p[i] for i in range(4)) + sum(p[i]**2 for i in range(4))))
    out = P(0); term = P(iL)
    for n in range(order+1):
        out += term; term = term * (-x) * P(iL)
    return out
def trunc(poly, order):
    d = poly.as_dict(); ti = GENS.index(t)
    return sp.Poly.from_dict({m: c for m, c in d.items() if m[ti] <= order}, *GENS, domain='QQ_I')

trcache = {}
def gtr(idx):
    key = tuple(idx)
    if key not in trcache:
        m = ONE
        for x in idx:
            if x is None: continue
            m = m * (g5 if x == 5 else g[x])
        trcache[key] = sp.nsimplify(sp.expand(m.trace()))
    return trcache[key]

def amplitude(left, mu, nu, order):
    """left: list of gamma indices (5 = g5) times overall coefficient handled by caller.
       Returns direct + crossed triangle numerator/denominator polynomial truncated at t^order.
       Vertices: i g^mu, i g^nu."""
    res = P(0)
    for (m1, kk1, m2, kk2) in ((mu, tk1, nu, tk2), (nu, tk2, mu, tk1)):
        num = P(0)
        for (x, cx) in Snum([0]*0 + list(l)):
            for (y, cy) in Snum(lin(l, kk1)):
                for (z, cz) in Snum(lin(l, tq)):
                    tv = gtr(left + [x, m1, y, m2, z])
                    if tv != 0:
                        num += cx*cy*cz*P(tv*I*I)
        den = trunc(invden([0,0,0,0], 0) * invden(kk1, order) * invden(tq, order), order)
        res += trunc(num * den, order)
    return res

# ---- integration rules ----
def dfact(c):
    r = 1
    for x in range(c-1, 0, -2): r *= x
    return r
D = 4 - 2*eps; r = 2 - 2*eps
radcache = {}
def radial(k, n):
    if (k, n) not in radcache:
        v = sp.pi**(D/2)*sp.gamma(k+D/2)*sp.gamma(n-k-D/2)/(sp.gamma(D/2)*sp.gamma(n))*M**(2*(k+D/2-n))
        radcache[(k, n)] = v
    return radcache[(k, n)]
def moment_GR(c):
    if any(x % 2 for x in c): return None
    i = (c[0]+c[1])//2; j = (c[2]+c[3])//2
    ang_par = sp.Integer(dfact(c[0])*dfact(c[1]))/(2**i*sp.factorial(i))
    ang_perp = sp.Integer(dfact(c[2])*dfact(c[3]))/(2**j*sp.factorial(j))
    split = sp.factorial(i)*sp.rf(r/2, j)/sp.rf(D/2, i+j)
    return ang_par*ang_perp*split, i+j
def moment_iso(c):
    if any(x % 2 for x in c): return None
    k = sum(c)//2; den = 1
    for x in range(k): den *= (4+2*x)
    return sp.Integer(dfact(c[0])*dfact(c[1])*dfact(c[2])*dfact(c[3]))/den, k

sercache = {}
def laurent(expr):
    key = expr
    if key not in sercache:
        ser = sp.series(expr, eps, 0, 1).removeO()
        sercache[key] = sp.expand(ser)
    return sercache[key]
def integrate(poly, rule):
    """poly in GENS; integrate over l with rule; return finite part (pole kept symbolically)."""
    acc = {}
    for monom, coeff in poly.terms():
        c_l = list(monom[:4]); n = monom[4]
        mon = rule(c_l)
        if mon is None: continue
        ang, k = mon
        w = laurent(ang*radial(k, n))
        ext = sp.Poly.from_dict({(0,)*5 + monom[5:]: coeff}, *GENS, domain='QQ_I').as_expr()
        acc[w] = acc.get(w, 0) + ext
    return sp.expand(sum(w*sp.expand(e) for w, e in acc.items()))

AMP = {}
for mu, nu, lam in itertools.product(range(4), repeat=3):
    a = amplitude([lam, 5], mu, nu, 1)            # left vertex i g^lam g5 : factor i added below
    AMP[(mu, nu, lam)] = a.as_expr().coeff(t, 1)*I
results = {}
for scheme, rule in (('GR', moment_GR), ('iso', moment_iso)):
    results[scheme] = {key: integrate(P(a), rule) for key, a in AMP.items()}
TP = {}
for mu, nu in itertools.product(range(4), repeat=2):
    a = P(amplitude([5], mu, nu, 2).as_expr().coeff(t, 2))
    vG = integrate(a, moment_GR); vI = integrate(a, moment_iso)
    assert sp.simplify(vG - vI) == 0, (mu, nu, vG, vI)
    TP[(mu, nu)] = vG

def nonzero(T): return {k: sp.factor(sp.simplify(v)) for k, v in T.items() if sp.simplify(v) != 0}
lines = []
for scheme in ('GR', 'iso'):
    T1 = results[scheme]
    nz = nonzero(T1)
    vec1 = {(nu, lam): sum(k1[m]*T1[(m, nu, lam)] for m in range(4)) for nu in range(4) for lam in range(4)}
    vec2 = {(mu, lam): sum(k2[n]*T1[(mu, n, lam)] for n in range(4)) for mu in range(4) for lam in range(4)}
    ax = {(mu, nu): sum(q[x]*T1[(mu, nu, x)] for x in range(4)) + 2*M*TP[(mu, nu)] for mu in range(4) for nu in range(4)}
    print('\n=== scheme', scheme, '===')
    print('T^(1) (O(k)) nonzero components:', nz)
    print('k1_mu T^{mu nu lam}  nonzero:', nonzero(vec1))
    print('k2_nu T^{mu nu lam}  nonzero:', nonzero(vec2))
    print('q_lam T^{mu nu lam} + 2M T_P^{mu nu} nonzero:', nonzero(ax))
    lines.append(scheme + ':' + repr(sorted((k, str(v)) for k, v in nz.items())))
    lines.append(scheme + '-vec1:' + repr(sorted((k, str(v)) for k, v in nonzero(vec1).items())))
    lines.append(scheme + '-ax:' + repr(sorted((k, str(v)) for k, v in nonzero(ax).items())))
print('\nT_P^(2) nonzero:', nonzero(TP))
lines.append('TP:' + repr(sorted((k, str(v)) for k, v in nonzero(TP).items())))
canon = '\n'.join(lines)
open('vva_gr.out', 'w').write(canon + '\n')
print('\nresult sha256:', hashlib.sha256(canon.encode()).hexdigest())
