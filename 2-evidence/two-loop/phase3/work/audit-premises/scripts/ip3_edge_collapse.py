"""Audit (premises), independent check IP3: exact edge collapse in the plane (S3 two-normal / GR_H) prescription
versus the ambient strict prescription, on a two-loop sunset/theta with open normal indices.

Model: momentum plane H of dimension 1 (component 0), normal space W of dimension N=2 (components 1,2).
Edges p1 = k, p2 = l, p3 = p - k - l with p = (P,0,0) in H. Schwinger weight exp(-sum a_e p_e^2).
Normalised Gaussian measure d^D k d^D l / pi^D.
  plane   : H part exact; W part = O(2) average of the numerator (explicit Haar average incl. reflection),
            rewritten in the Gram invariants u=k.k, v=l.l, w=k.l of the normal parts, then two-vector
            Wishart moments with nu degrees of freedom (nu symbolic; nu = 2 - 2 eps), scalar factor det(A)^(-(1+nu)/2).
  ambient : strict 2-dim normal Wick contractions, scalar factor det(A)^(-(3-2eps)/2).
Numerator F has open normal indices contracted with fixed external normal vectors x, y.
Claims tested (Lemma P step 2 / THEORY-D2; B20-source-ward 'G_P[p_e^2 F] = -d_{a_e} G_P[F]';
TWO-LOOP-PROOFS 'ambient extra term +eps*Omega_e', Omega_e = d_{a_e} log det A):
   plane  : G_P[p_e^2 F] + d_{a_e} G_P[F] = 0                      identically in nu, for e = 1,2,3;
   ambient: G_A[p_e^2 F] + d_{a_e} G_A[F] = eps*Omega_e*G_A[F]      identically in eps.
Exact rational-function arithmetic (sympy). Run: python -B ip3_edge_collapse.py
"""
import sympy as sp, hashlib, json, itertools
a1, a2, a3, P = sp.symbols('a1 a2 a3 P', positive=True)
nu, eps = sp.symbols('nu epsilon')
kH, lH, k1, k2, l1, l2 = sp.symbols('kH lH k1 k2 l1 l2')
u, v, w = sp.symbols('u v w')
c, s = sp.symbols('c s')
A = sp.Matrix([[a1 + a3, a3], [a3, a2 + a3]]); detA = sp.expand(A.det()); Ainv = A.inv()
b = sp.Matrix([a3*P, a3*P]); cc = a3*P**2
Phi = sp.together((b.T*Ainv*b)[0] - cc)            # exponent of the scalar factor
mu = Ainv*b; Sig = Ainv/2; Kc = Ainv/2                 # H mean and covariance; normal per-component covariance
x = (2, -1); y = (1, 3)
xk = x[0]*k1 + x[1]*k2; yl = y[0]*l1 + y[1]*l2; xl = x[0]*l1 + x[1]*l2; yk = y[0]*k1 + y[1]*k2
uu = k1**2 + k2**2; vv = l1**2 + l2**2; ww = k1*l1 + k2*l2
F = kH*lH*xk*yl + 3*uu*ww - xl**2 + 2*kH**2 + xk*yk*xl*yl - 5*lH*kH*vv
pe2 = [kH**2 + uu, lH**2 + vv, (P - kH - lH)**2 + uu + vv + 2*ww]

def gauss2_moment(i, j, mean, cov):
    """E[X^i Y^j] for a bivariate Gaussian with given mean and covariance (exact)."""
    s1, s2 = sp.symbols('s1 s2')
    gen = sp.exp(s1*mean[0] + s2*mean[1] + (cov[0, 0]*s1**2 + 2*cov[0, 1]*s1*s2 + cov[1, 1]*s2**2)/2)
    return sp.diff(gen, s1, i, s2, j).subs({s1: 0, s2: 0})
_mc = {}
def EH(poly):
    q = sp.Poly(sp.expand(poly), kH, lH); tot = 0
    for (i, j), co in q.terms():
        key = (i, j)
        if key not in _mc: _mc[key] = sp.simplify(gauss2_moment(i, j, mu, Sig))
        tot += co*_mc[key]
    return tot

def trig_avg(i, j):  # (1/2pi) int cos^i sin^j
    if i % 2 or j % 2: return 0
    return sp.factorial2(i - 1)*sp.factorial2(j - 1)/sp.factorial2(i + j)
def o2_average(poly):
    rot = {k1: c*k1 - s*k2, k2: s*k1 + c*k2, l1: c*l1 - s*l2, l2: s*l1 + c*l2}
    q = sp.Poly(sp.expand(poly.xreplace(rot)), c, s); tot = 0
    for (i, j), co in q.terms(): tot += co*trig_avg(i, j)
    tot = sp.expand(tot)
    refl = sp.expand(tot.xreplace({k2: -k2, l2: -l2}))
    return sp.expand((tot + refl)/2)
def to_uvw(poly):
    """Express an O(2)-invariant polynomial in k1,k2,l1,l2 (coefficients may involve kH,lH,P) via u,v,w."""
    q = sp.Poly(sp.expand(poly), k1, k2, l1, l2)
    degs = {sum(m) for m in q.monoms()}
    ans = 0; unknowns = []; ansatz = 0
    for d in degs:
        assert d % 2 == 0
        for a in range(d//2 + 1):
            for bb in range(d//2 + 1 - a):
                cdeg = d//2 - a - bb
                cs = sp.Symbol('C_%d_%d_%d' % (a, bb, cdeg)); unknowns.append(cs)
                ansatz += cs*u**a*v**bb*w**cdeg
    expr = sp.expand(ansatz.xreplace({u: uu, v: vv, w: ww}) - poly)
    eqs = sp.Poly(expr, k1, k2, l1, l2).coeffs()
    sol = sp.solve(eqs, unknowns, dict=True); assert len(sol) == 1
    res = sp.expand(ansatz.xreplace(sol[0]))
    assert sp.expand(res.xreplace({u: uu, v: vv, w: ww}) - poly) == 0
    return res
t11, t12, t22 = sp.symbols('t11 t12 t22')
Tm = sp.Matrix([[t11, t12/2], [t12/2, t22]])
Xw = sp.expand(1 - (sp.eye(2) - 2*Kc*Tm).det())
_wc = {}
def wishart(a, bb, cdeg):
    key = (a, bb, cdeg)
    if key not in _wc:
        n = a + bb + cdeg
        ser = sum(sp.rf(nu/2, j)*Xw**j/sp.factorial(j) for j in range(n + 1))
        co = sp.Poly(sp.expand(ser), t11, t22, t12).coeff_monomial(t11**a*t22**bb*t12**cdeg)
        _wc[key] = sp.together(co*sp.factorial(a)*sp.factorial(bb)*sp.factorial(cdeg))
    return _wc[key]
def EW_plane(poly):
    q = sp.Poly(to_uvw(o2_average(poly)), u, v, w); tot = 0
    for (a, bb, cdeg), co in q.terms(): tot += co*wishart(a, bb, cdeg)
    return tot
def EW_strict(poly):
    """strict 2-dim Wick: components i=1,2 independent, (k_i,l_i) ~ N(0,Kc)."""
    q = sp.Poly(sp.expand(poly), k1, l1, k2, l2); tot = 0
    for (i1, j1, i2, j2), co in q.terms():
        tot += co*gauss2_moment(i1, j1, (0, 0), Kc)*gauss2_moment(i2, j2, (0, 0), Kc)
    return tot
def EH_then_W(poly, EW):
    # integrate normal part first (coefficients in kH,lH), then H part
    return EH(sp.expand(EW(poly)))
alphas = [a1, a2, a3]
Omega = [sp.together(sp.diff(detA, al)/detA) for al in alphas]
res = {}
for name, EW, Dpref, extra in (('plane', EW_plane, 1 + nu, 0), ('ambient', EW_strict, 3 - 2*eps, 1)):
    EF = sp.together(EH_then_W(F, EW))
    rows = []
    for e in range(3):
        Ep = sp.together(EH_then_W(sp.expand(pe2[e]*F), EW))
        dlogS = -Dpref/2*Omega[e] + sp.diff(Phi, alphas[e])
        lhs = Ep + dlogS*EF + sp.diff(EF, alphas[e])          # [G[p_e^2 F] + d_e G[F]] / S
        rhs = extra*eps*Omega[e]*EF
        diff = sp.simplify(sp.together(lhs - rhs))
        rows.append(dict(edge=e + 1, identity_holds=bool(diff == 0)))
    res[name] = rows
# a control: the plane identity must FAIL if the plane scalar factor is given the ambient dimension (mismatch)
EF = sp.together(EH_then_W(F, EW_plane)); Ep = sp.together(EH_then_W(sp.expand(pe2[0]*F), EW_plane))
ctrl = sp.simplify(sp.together(Ep + (-(3 - 2*eps)/2*Omega[0] + sp.diff(Phi, a1))*EF + sp.diff(EF, a1)))
res['control_plane_numerators_with_ambient_scalar_factor_nonzero'] = bool(ctrl != 0)
res['plane_at_nu2_equals_ambient_at_eps0'] = bool(sp.simplify(EF.subs(nu, 2) - sp.together(EH_then_W(F, EW_strict))) == 0)
s_ = json.dumps(res, indent=1); print(s_); print('result sha256:', hashlib.sha256(s_.encode()).hexdigest())
