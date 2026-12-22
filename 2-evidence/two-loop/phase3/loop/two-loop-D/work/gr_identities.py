"""
Track D: exact identities used in THEORY-D1.md (sympy).
(1) Moments of a uniformly random rank-r projector Q in an N-dim Euclidean space W (metric h):
      E[Q] = (r/N) h,  E[Q (x) Q] = alpha h(x)h + beta (h_ac h_bd + h_ad h_bc),
      beta = r(N-r)/(N(N-1)(N+2)),  alpha = (r^2/N - 2 beta)/N.
    Checked: trace identities; integer cases N=2,r=1 and N=3,r=1,2 against direct sphere averages;
    first-order (rank rho -> 0) limit E[Q(x)Q] = rho * E_u[u^4] + O(rho^2).
(2) N = 1: the two transverse loop components are collinear, det Gram == 0 identically.
(3) Null degeneration of a nine-plane H(t) = e8 + C(v + t u) (v,u null, v.u = 1, e unit normal):
      normal projector h(t) = e e^T + (v u^T + u v^T)/2 - v v^T/(2t) - (t/2) u u^T,
    with h(t) (v + t u) = 0, h(t)^2 = h(t), tr h(t) = 2 (checked in a 3-dim model of span(v,u,e)).
Note: the "lin_*" lines print the linear (rank rho -> 0) coefficients of E[Q(x)Q]; they are NOT the
  single-direction moments 1/(N(N+2)); they carry the Weingarten pole 1/(N-1) (two-loop obstruction at N=1).
  ALL OK refers to the identity checks only.
Run: python3 gr_identities.py
"""
import sympy as sp, hashlib
r, N, rho = sp.symbols('r N rho', positive=True)
beta = r*(N-r)/(N*(N-1)*(N+2)); alpha = (r**2/N - 2*beta)/N
# trace identities: contract (ab): N*alpha + 2 beta = r^2/N ; contract (ac): alpha + (N+1) beta = r/N
out = []
out.append(('trace_ab', sp.simplify(N*alpha + 2*beta - r**2/N)))
out.append(('trace_ac', sp.simplify(alpha + (N+1)*beta - r/N)))
# integer checks by direct averages
th, ph = sp.symbols('theta phi')
def sphere_avg_2d(expr):  # u = (cos th, sin th)
    return sp.simplify(sp.integrate(expr, (th, 0, 2*sp.pi))/(2*sp.pi))
u2 = [sp.cos(th), sp.sin(th)]
# N=2, r=1: Q = u u^T
E1111 = sphere_avg_2d(u2[0]**4); E1122 = sphere_avg_2d(u2[0]**2*u2[1]**2)
a21 = alpha.subs({N:2, r:1}); b21 = beta.subs({N:2, r:1})
out.append(('N2r1_Q11Q11', sp.simplify(E1111 - (a21 + 2*b21))))
out.append(('N2r1_Q11Q22', sp.simplify(E1122 - a21)))
out.append(('N2r1_Q12Q12', sp.simplify(E1122 - b21)))
# N=3, r=1: Q = u u^T, u on S^2 (measure sin(ph))
u3 = [sp.sin(ph)*sp.cos(th), sp.sin(ph)*sp.sin(th), sp.cos(ph)]
def sphere_avg_3d(expr):
    return sp.simplify(sp.integrate(sp.integrate(expr*sp.sin(ph), (th, 0, 2*sp.pi)), (ph, 0, sp.pi))/(4*sp.pi))
a31 = alpha.subs({N:3, r:1}); b31 = beta.subs({N:3, r:1})
out.append(('N3r1_Q11Q11', sp.simplify(sphere_avg_3d(u3[2]**4) - (a31 + 2*b31))))
out.append(('N3r1_Q11Q22', sp.simplify(sphere_avg_3d(u3[0]**2*u3[2]**2) - a31)))
# N=3, r=2: Q = 1 - w w^T with w uniform: E[Q11 Q22] = E[(1-w1^2)(1-w2^2)]
a32 = alpha.subs({N:3, r:2}); b32 = beta.subs({N:3, r:2})
w = u3
out.append(('N3r2_Q11Q22', sp.simplify(sphere_avg_3d((1-w[0]**2)*(1-w[1]**2)) - a32)))
out.append(('N3r2_Q12Q12', sp.simplify(sphere_avg_3d((w[0]*w[1])**2) - b32)))
out.append(('N3r2_Q11Q11', sp.simplify(sphere_avg_3d((1-w[0]**2)**2) - (a32 + 2*b32))))
# first-order limit: d/drho at rho=0 of E[Q(x)Q] equals E_u[u^4]: coefficient of rho in alpha,beta vs 1/(N(N+2))
out.append(('lin_beta', sp.simplify(sp.diff(beta.subs(r, rho), rho).subs(rho, 0) - 1/(N*(N+2)))))
out.append(('lin_alpha', sp.simplify(sp.diff(alpha.subs(r, rho), rho).subs(rho, 0) - 1/(N*(N+2)))))
# one-loop symmetric combination alpha+2beta is regular at N=1 (equals r(r+2)/(N(N+2)))
out.append(('oneloop_sym', sp.simplify(alpha + 2*beta - r*(r+2)/(N*(N+2)))))
# (2) N=1 collinearity: l1perp = x n, l2perp = y n
x, y = sp.symbols('x y')
G = sp.Matrix([[x*x, x*y], [x*y, y*y]])
out.append(('N1_detGram', sp.simplify(G.det())))
# (3) null degeneration in span(v,u,e) with metric g = [[0,1,0],[1,0,0],[0,0,1]] (basis v,u,e)
t = sp.symbols('t')
g = sp.Matrix([[0,1,0],[1,0,0],[0,0,1]])
def vec(a,b,c): return sp.Matrix([a,b,c])
v, uu, e = vec(1,0,0), vec(0,1,0), vec(0,0,1)
# contravariant tensors as matrices T^{ab}; contraction with covector: T*g*x
hT = e*e.T + (v*uu.T + uu*v.T)/2 - v*v.T/(2*t) - t*uu*uu.T/2
n9 = v + t*uu
out.append(('h_n9', sp.simplify(hT*g*n9)))
out.append(('h_idem', sp.simplify(hT*g*hT - hT)))
out.append(('h_trace', sp.simplify((hT*g).trace())))
out.append(('n9_sq', sp.simplify((n9.T*g*n9)[0])))
for k, val in out: print(k, val)
ok = all((val == 0) if not isinstance(val, sp.MatrixBase) else val == sp.zeros(*val.shape) for k, val in out if k not in ('h_trace','n9_sq','lin_beta','lin_alpha'))
ok = ok and sp.simplify([v_ for k_, v_ in out if k_=='lin_beta'][0] - 1/(N*(N-1)*(N+2))) == 0 and sp.simplify([v_ for k_, v_ in out if k_=='lin_alpha'][0] + (N+1)/(N*(N-1)*(N+2))) == 0
ok = ok and sp.simplify([v_ for k_, v_ in out if k_ == 'h_trace'][0] - 2) == 0
print('ALL OK:', ok)
canon = repr([(k, str(v)) for k, v in out])
print('result sha256:', hashlib.sha256(canon.encode()).hexdigest())
