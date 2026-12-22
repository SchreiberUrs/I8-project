"""Audit (premises), independent check IP4: is the plane prescription a convergent weighted integral?
(a) Angular factor of the coupled weight. For two vectors in R^N (N = dim W), det Gram = |k|^2 |l|^2 sin^2(theta);
    E_theta[(sin^2 theta)^(-eps)] = Gamma(N/2) Gamma((N-1)/2 - eps) / (Gamma((N-1)/2) Gamma(N/2 - eps)):
    the angular integral converges only for Re eps < (N-1)/2.
(b) Joint homogeneity: the weight scales as lambda^(-4 eps) under (k,l) -> lambda (k,l); an overall UV
    superficial degree omega needs Re eps > omega/4. Per-loop: lambda^(-2 eps) on one loop momentum.
    For the weight-twenty residues of the project (residue polynomial degree 20, e.g. B20's (p^2)^10 CS sector,
    or the 11D scalar sunset with omega = 22-6 = 16) the two windows are disjoint for every N <= 10 at omega >= 18,
    and for N = 2 already at omega >= 2.
(c) Bartlett factorisation of the normalisation: E[det Gram^(-eps)] over two standard Gaussian vectors in R^N
    equals E_N[|k|^(-2eps)] * E_(N-1)[|k'|^(-2eps)]  (B20 c_{2,N} = c_{1,N} c_{1,N-1}), and the pointwise identity
    det Gram(a,b) = |a|^2 |P_{a^perp} b|^2.
Exact (sympy). Run: python -B ip4_domain.py
"""
import sympy as sp, json, hashlib
eps, N, th = sp.symbols('epsilon N theta', positive=True)
out = {}
# (a) closed form, checked against direct integration at N=2,3 for a rational eps where convergent
ang = sp.gamma(N/2)*sp.gamma((N - 1)/2 - eps)/(sp.gamma((N - 1)/2)*sp.gamma(N/2 - eps))
checks = []
for Nn, e in ((2, sp.Rational(1, 4)), (3, sp.Rational(1, 3)), (4, sp.Rational(1, 2))):
    dens = sp.sin(th)**(Nn - 2)
    num = sp.Integral(dens*(sp.sin(th)**2)**(-e), (th, 0, sp.pi)).evalf(30)
    den = sp.Integral(dens, (th, 0, sp.pi)).evalf(30)
    checks.append([Nn, str(e), str(sp.N(num/den, 25)), str(sp.N(ang.subs({N: Nn, eps: e}), 25))])
out['angular_closed_form_checks(N,eps,numeric,closed)'] = checks
out['angular_pole_at'] = 'eps = (N-1)/2  (first pole of Gamma((N-1)/2 - eps))'
win = []
for Nn in range(2, 11):
    for omega in (2, 8, 16, 20):
        lo = sp.Rational(omega, 4); hi = sp.Rational(Nn - 1, 2)
        win.append([Nn, omega, str(lo), str(hi), bool(lo < hi)])
out['windows(N,omega,UV needs Re eps >,angle needs Re eps <,overlap)'] = win
# (c) Bartlett: Wishart_2(N, I) => E[det^(-eps)] = 4^(-eps) Gamma_2(N/2-eps)/Gamma_2(N/2), Gamma_2(a)=sqrt(pi)Gamma(a)Gamma(a-1/2)
G2 = lambda a: sp.sqrt(sp.pi)*sp.gamma(a)*sp.gamma(a - sp.Rational(1, 2))
lhs = 4**(-eps)*G2(N/2 - eps)/G2(N/2)
one = lambda n: 2**(-eps)*sp.gamma(n/2 - eps)/sp.gamma(n/2)   # E |k|^(-2eps) for standard Gaussian in R^n
out['bartlett_factorisation'] = bool(sp.simplify(sp.gammasimp(lhs/(one(N)*one(N - 1)))) == 1)
a = sp.Matrix(sp.symbols('a1:6')); bvec = sp.Matrix(sp.symbols('b1:6'))
gram = (a.T*a)[0]*(bvec.T*bvec)[0] - ((a.T*bvec)[0])**2
proj = bvec - a*((a.T*bvec)[0]/(a.T*a)[0])
out['gram_factorisation_pointwise'] = bool(sp.simplify(gram - (a.T*a)[0]*(proj.T*proj)[0]) == 0)
s = json.dumps(out, indent=1); print(s); print('result sha256:', hashlib.sha256(s.encode()).hexdigest())
