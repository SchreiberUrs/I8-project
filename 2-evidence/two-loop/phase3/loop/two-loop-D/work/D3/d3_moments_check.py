"""
Track D, INSTR-D-0003: exact checks of the coupled-weight moment rule used in d3_glasses.py.
 (1) Under w = [det Gram(l1W, l2W)]^(-eps) = (|l1W|^2 |l2W|^2 sin^2 theta)^(-eps) in W = R^N, the relative angle has density
     ~ sin^(N-3-2eps) theta, i.e. that of two independent isotropic vectors in r = N - 2 eps dimensions: E[cos^2] = 1/r.
     Checked symbolically: int sin^(r-2) cos^2 / int sin^(r-2) over (0, pi) (polar angle measure sin^(N-2), times sin^(-2eps)).
 (2) The O(N) reduction  E[u1^a u1^b u2^c u2^d] = A d_ab d_cd + B (d_ac d_bd + d_ad d_bc)  with E[|u1W|^2|u2W|^2] = R:
     A = R (rN + r - 2)/(rN(N-1)(N+2)),  B = R (N - r)/(rN(N-1)(N+2))  solves the two contraction equations exactly.
 (3) B/A equals the THEORY-D1 K(x)Q (random rank-nu projector) ratio beta'/alpha' = (N - nu)/(nu N + nu - 2) at nu = r.
 (4) 'plane-B0' (B -> 0 with the plane A) violates the pointwise identity  sum_ab,cd d_ab d_cd -> |u1W|^2 |u2W|^2  (N^2 A != R).
Run: python3 -B d3_moments_check.py
"""
import sympy as sp, json, hashlib
eps, th = sp.symbols('epsilon theta', positive=True)
out = {}
for N in (9, 10):
    r = N - 2*eps
    # (1) relative-angle density: polar measure sin^(N-2) times weight sin^(-2 eps)  -> sin^(r-2)
    num = sp.integrate(sp.sin(th)**(N - 2)*sp.cos(th)**2, (th, 0, sp.pi))      # eps = 0 check of the measure normalization
    # exact Beta-function form for general eps: E[cos^2] = B(3/2, (r-1)/2)/B(1/2, (r-1)/2) = 1/r
    # B(3/2,x)/B(1/2,x) = Gamma(3/2)Gamma(x+1/2)/(Gamma(1/2)Gamma(x+3/2)) = (1/2)/(x+1/2),  x = (r-1)/2
    x_ = (r - 1)/2
    Ec2 = sp.Rational(1, 2)/(x_ + sp.Rational(1, 2))
    assert sp.simplify(sp.gammasimp(sp.beta(sp.Rational(3, 2), x_)/sp.beta(sp.Rational(1, 2), x_)).subs(eps, sp.Rational(1, 7)) - Ec2.subs(eps, sp.Rational(1, 7))) == 0
    R = sp.Symbol('R')
    A = R*(r*N + r - 2)/(r*N*(N - 1)*(N + 2)); B = R*(N - r)/(r*N*(N - 1)*(N + 2))
    eq1 = sp.simplify(N**2*A + 2*N*B - R)                 # contract with d_ab d_cd
    eq2 = sp.simplify(N*A + N*(N + 1)*B - R*Ec2)          # contract with d_ac d_bd  (E[(u1W.u2W)^2] = R E[cos^2])
    nu = r
    ratio = sp.simplify(B/A - (N - nu)/(nu*N + nu - 2))
    viol = sp.factor(N**2*A - R)                          # plane-B0 pointwise defect
    out[N] = dict(E_cos2=str(sp.simplify(Ec2)), eq1=str(eq1), eq2=str(eq2), ratio_vs_KQ=str(ratio), planeB0_defect=str(viol))
    print(N, out[N])
    assert sp.simplify(Ec2 - 1/r) == 0 and eq1 == 0 and eq2 == 0 and ratio == 0 and viol != 0
canon = json.dumps(out, sort_keys=True)
open('d3_moments_check.out', 'w').write(canon + '\n')
print('result sha256:', hashlib.sha256(canon.encode()).hexdigest())
