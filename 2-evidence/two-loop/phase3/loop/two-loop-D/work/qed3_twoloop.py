"""
Track D: two-loop calibration of the plane (GR / S3 two-normal) prescription in an odd-dimensional
gauge theory with the I8 structure (odd D, no one-loop UV poles, a simple overall two-loop pole).

Model: Euclidean QED_3, two-component Dirac fermion of mass M (Pauli matrices, exact 3D Clifford
algebra), Feynman-gauge photon. Quantity: two-loop vacuum polarization at zero momentum,
Pi^{mu nu}(0) = 2 x [self-energy insertion] + [vertex] diagrams (common factors dropped).
Gauge Ward identity: q_mu Pi^{mu nu}(q) = 0 for q in the external plane H  =>  P_H Pi(0) P_H... = 0,
i.e. every component Pi^{a nu}(0) with a in H must vanish.

Prescriptions (all with exact 3D numerator algebra, Schwinger representation, D = 3 - 2 eps):
  'ambient' : Wick contractions of loop momenta with delta (trace 3), scalar Gaussian in D dims
              (= S3's (det A)^eps strict-tensor prescription; local, covariant, not Ward preserving).
  'GR_N2'   : H = span(e1), W = span(e2,e3), N = 2: parallel moments exact 1-dim, transverse moments
              = Wick with K (x) Q, Q a random rank-nu projector in W, nu = 2 - 2 eps (= Wishart rule).
  'GR_N1'   : H = span(e1,e2), W = span(e3), N = 1: transverse moments with E[Q33] = nu,
              E[Q33^2] = nu(nu+2)/3, nu = 1 - 2 eps (the only O(1)-covariant continuation of the
              projector rule; it is not a genuine weighted integral, cf. THEORY-D1 Lemma 2(ii)).
Masters: Itilde(n1,n2,n3; d) = int dalpha alpha^(n-1) U^(-d/2) e^(-M^2(a1+a2))
       = G(n3)G(d/2-n3)G(Sn-d)G(n1+n3-d/2)G(n2+n3-d/2) / (G(d/2)G(n1+n2+2n3-d)) * M^(2(d-Sn)),
derived in the report (alpha_3 integral, then polar variables); all results are expressed as
rational functions of eps times the reference master Itilde(1,1,1; D)-normalised Gamma structure.
Run: python3 qed3_twoloop.py
"""
import sympy as sp, itertools, hashlib
from sympy import I

s1 = sp.Matrix([[0, 1], [1, 0]]); s2 = sp.Matrix([[0, -I], [I, 0]]); s3 = sp.Matrix([[1, 0], [0, -1]])
g = [s1, s2, s3]
for a in range(3):
    for b in range(3):
        assert g[a]*g[b] + g[b]*g[a] == 2*(1 if a == b else 0)*sp.eye(2)
l = sp.symbols('l1:4'); k = sp.symbols('k1:4')
M, eps = sp.symbols('M epsilon', positive=True)
GENS = (*l, *k, M)
def P(x): return sp.Poly(x, *GENS, domain='QQ_I')
def Snum(p):  # numerator of S(p) = (-i pslash + M)/(p^2+M^2), as list of (gamma index or None, poly)
    return [(i, P(-I*p[i])) for i in range(3)] + [(None, P(M))]
trc = {}
def gtr(idx):
    key = tuple(idx)
    if key not in trc:
        m = sp.eye(2)
        for x in idx:
            if x is not None: m = m*g[x]
        trc[key] = sp.expand(m.trace())
    return trc[key]
lk = [l[i] + k[i] for i in range(3)]
def chain_trace(seq):
    """seq: list of items, each ('V', index) for vertex i*gamma^index or ('S', momentum list).
       Returns polynomial trace."""
    # expand product: each S contributes sum over choices; vertices contribute fixed gamma with factor i
    items = []
    for it in seq:
        if it[0] == 'V': items.append([(it[1], P(I))])
        else: items.append(Snum(it[1]))
    res = P(0)
    for choice in itertools.product(*items):
        idx = [c[0] for c in choice]
        tv = gtr(idx)
        if tv == 0: continue
        term = P(tv)
        for c in choice: term = term*c[1]
        res += term
    return res
# diagrams at q = 0; photon index alpha summed (Feynman gauge delta)
def numerators(mu, nu):
    tot = {}
    # self-energy insertions: S(l)^3 S(l+k), powers (3,1,1); two placements
    se = P(0)
    for al in range(3):
        se += chain_trace([('V', mu), ('S', list(l)), ('V', al), ('S', lk), ('V', al), ('S', list(l)), ('V', nu), ('S', list(l))])
        se += chain_trace([('V', mu), ('S', list(l)), ('V', nu), ('S', list(l)), ('V', al), ('S', lk), ('V', al), ('S', list(l))])
    tot[(3, 1, 1)] = se
    # vertex correction: S(l) S(l+k) S(l+k) S(l), powers (2,2,1)
    vx = P(0)
    for al in range(3):
        vx += chain_trace([('V', mu), ('S', list(l)), ('V', al), ('S', lk), ('V', nu), ('S', lk), ('V', al), ('S', list(l))])
    tot[(2, 2, 1)] = vx
    return tot

# ---- moments ----
K11, K12, K22 = sp.symbols('K11 K12 K22')
s_, t_ = sp.symbols('s t')
def biv_moment(a, b):
    """E[x^a y^b] for a centred bivariate Gaussian with covariance [[K11,K12],[K12,K22]]"""
    if (a + b) % 2: return 0
    h = (a + b)//2
    X = (K11*s_**2 + 2*K12*s_*t_ + K22*t_**2)/2
    poly = sp.Poly(sp.expand(X**h/sp.factorial(h)), s_, t_)
    return poly.coeff_monomial(s_**a*t_**b)*sp.factorial(a)*sp.factorial(b)
nu = sp.Symbol('nu')
def perp_moments_N2(ex):
    """ex = (a2,a3,b2,b3): E over Gaussian with cov K(x)Q, Q random rank-nu projector in R^2 (N=2)."""
    a2, a3, b2, b3 = ex
    deg = a2 + a3 + b2 + b3
    if deg % 2: return 0
    h = deg//2
    N = 2
    beta = nu*(N - nu)/(N*(N - 1)*(N + 2)); alpha = (nu**2/N - 2*beta)/N
    S = [sp.Symbol('S2'), sp.Symbol('S3')]; T = [sp.Symbol('T2'), sp.Symbol('T3')]
    q = [[sp.Symbol('q%d%d' % (min(i, j), max(i, j))) for j in range(2)] for i in range(2)]
    X = sum((K11*S[i]*S[j] + 2*K12*S[i]*T[j] + K22*T[i]*T[j])*q[i][j] for i in range(2) for j in range(2))/2
    expr = sp.expand(X**h/sp.factorial(h))
    poly = sp.Poly(expr, *S, *T)
    c = poly.coeff_monomial(S[0]**a2*S[1]**a3*T[0]**b2*T[1]**b3)*sp.factorial(a2)*sp.factorial(a3)*sp.factorial(b2)*sp.factorial(b3)
    c = sp.expand(c)
    # replace products of q's by expectations
    qs = sorted({x for x in c.free_symbols if x.name.startswith('q')}, key=lambda x: x.name)
    def idx(qsym): return (int(qsym.name[1]), int(qsym.name[2]))
    out = 0
    for mon, co in sp.Poly(c, *qs).terms() if qs else [((), c)]:
        fac = []
        for qsym, e in zip(qs, mon): fac += [idx(qsym)]*e
        if len(fac) == 0: val = 1
        elif len(fac) == 1:
            i, j = fac[0]; val = (nu/N)*(1 if i == j else 0)
        elif len(fac) == 2:
            (i, j), (r, s) = fac
            d = lambda x, y: 1 if x == y else 0
            val = alpha*d(i, j)*d(r, s) + beta*(d(i, r)*d(j, s) + d(i, s)*d(j, r))
        else: raise ValueError('degree > 2 in Q not needed here')
        out += co*val
    return sp.expand(out)
def perp_moment_N1(a3, b3):
    deg = a3 + b3
    if deg % 2: return 0
    h = deg//2
    EQ = {0: 1, 1: nu, 2: nu*(nu + 2)/3}[h]
    return sp.expand(biv_moment(a3, b3)*EQ)
def moment(scheme, ea, eb):
    """ea = exponents of l components, eb = exponents of k components"""
    if scheme == 'ambient':
        out = 1
        for i in range(3): out *= biv_moment(ea[i], eb[i])
        return out, 3 - 2*eps
    if scheme == 'GR_N2':
        return sp.expand(biv_moment(ea[0], eb[0])*sp.sympify(perp_moments_N2((ea[1], ea[2], eb[1], eb[2]))).subs(nu, 2 - 2*eps)), 3 - 2*eps
    if scheme == 'GR_N1':
        return sp.expand(biv_moment(ea[0], eb[0])*biv_moment(ea[1], eb[1])*sp.sympify(perp_moment_N1(ea[2], eb[2])).subs(nu, 1 - 2*eps)), 3 - 2*eps

a1, a2, a3 = sp.symbols('a1 a2 a3', positive=True)
U = a1*a2 + a1*a3 + a2*a3
Ksub = {K11: (a2 + a3)/(2*U), K12: -a2/(2*U), K22: (a1 + a2)/(2*U)}
D = 3 - 2*eps
def Itilde(n1, n2, n3, d):
    Sn = n1 + n2 + n3
    return sp.gamma(n3)*sp.gamma(d/2 - n3)*sp.gamma(Sn - d)*sp.gamma(n1 + n3 - d/2)*sp.gamma(n2 + n3 - d/2) / (sp.gamma(d/2)*sp.gamma(n1 + n2 + 2*n3 - d)) * M**(2*(d - Sn))
REF = Itilde(1, 1, 1, D)
ratio_cache = {}
def master_ratio(n1, n2, n3, d):
    key = (n1, n2, n3, sp.simplify(d - D))
    if key not in ratio_cache:
        ratio_cache[key] = sp.simplify(sp.gammasimp(Itilde(n1, n2, n3, d)/REF))
    return ratio_cache[key]
def integrate(numpoly, powers, scheme):
    n1, n2, n3 = powers
    acc = 0
    for mon, co in numpoly.terms():
        ea, eb, em = mon[0:3], mon[3:6], mon[6]
        mom, Dd = moment(scheme, ea, eb)
        if mom == 0: continue
        momK = sp.Poly(sp.expand(mom), K11, K12, K22)
        for kmon, kco in momK.terms():
            p = sum(kmon)
            alpha_poly = sp.Poly(sp.expand((a2 + a3)**kmon[0]*(-a2)**kmon[1]*(a1 + a2)**kmon[2]), a1, a2, a3)
            for amon, aco in alpha_poly.terms():
                c1, c2, c3 = amon
                # int prod dalpha alpha^(n-1)/Gamma(n) * alpha^c * U^(-D/2-p) e^(-M^2(a1+a2)), times K prefactor 1/2^p
                val = master_ratio(n1 + c1, n2 + c2, n3 + c3, Dd + 2*p) / (sp.gamma(n1)*sp.gamma(n2)*sp.gamma(n3)) / 2**p
                acc += co*M**em*kco*aco*val
    return sp.simplify(sp.factor(sp.expand(acc)))
REFlaurent = sp.series(REF.subs(M, 1), eps, 0, 2).removeO()
print('reference master Itilde(1,1,1;D) at M=1:', sp.simplify(REFlaurent))
results = {}
NUM = {(mu, nu_): numerators(mu, nu_) for mu in range(3) for nu_ in range(3)}
for scheme in ('ambient', 'GR_N2', 'GR_N1'):
    Pi = {}
    for key, parts in NUM.items():
        Pi[key] = sp.factor(sp.simplify(sum(integrate(pp, pw, scheme) for pw, pp in parts.items())))
    results[scheme] = Pi
    print('\n===', scheme, '===  (Pi^{mu nu}(0) / Itilde(1,1,1;D), M-power included)')
    for key in sorted(Pi):
        if Pi[key] != 0:
            full = sp.series(Pi[key]*REFlaurent, eps, 0, 1).removeO()
            print(key, 'R =', Pi[key], '   Pi(eps->0) =', sp.simplify(full))
canon = repr({s: sorted((k_, str(v)) for k_, v in Pi_.items()) for s, Pi_ in results.items()})
open('qed3_twoloop.out', 'w').write(canon + '\n')
print('\nresult sha256:', hashlib.sha256(canon.encode()).hexdigest())
