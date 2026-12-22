"""Audit (premises), independent check IP1.
(a) Linearised two-pair moments of a formal rank-rho projector in N normals, from the two trace
    identities only; compare with THEORY-D1 Lemma 3 (D1 §4) and NOTE-B-0020-1.
(b) Degree-4 open-index normal moments: O(N) average followed by two-vector Wishart(nu) moments
    versus the 'random rank-nu projector' Wick model used in qed3_twoloop.py (alpha, beta of D1 Lemma 2).
Exact (sympy). Run: python -B ip1_projector_coeffs.py
"""
import sympy as sp, hashlib, json
N, rho, nu = sp.symbols('N rho nu')
al, be = sp.symbols('alpha beta')
sol = sp.solve([N*al + 2*be - rho**2/N, al + (N+1)*be - rho/N], [al, be], dict=True)[0]
alpha_r, beta_r = sp.factor(sol[al]), sp.factor(sol[be])
ap = sp.factor(sp.diff(alpha_r, rho).subs(rho, 0)); bp = sp.factor(sp.diff(beta_r, rho).subs(rho, 0))
out = {}
out['beta(rho)'] = str(beta_r); out['alpha(rho)'] = str(alpha_r)
out["alpha'(0)"] = str(ap); out["beta'(0)"] = str(bp)
out['N=2 (alpha_prime,beta_prime)'] = [str(ap.subs(N, 2)), str(bp.subs(N, 2))]
d1_alpha = -(N+1)/(N*(N-1)*(N+2)); d1_beta = 1/(N*(N-1)*(N+2))   # as printed in THEORY-D1 §4
out['D1 printed at N=2'] = [str(d1_alpha.subs(N, 2)), str(d1_beta.subs(N, 2))]
out['D1 printed = correct - 1/(N(N+2))'] = bool(sp.simplify(d1_alpha - (ap - 1/(N*(N+2)))) == 0 and sp.simplify(d1_beta - (bp - 1/(N*(N+2)))) == 0)
out['D1 printed satisfies trace eqs (linearised)'] = [str(sp.simplify(N*d1_alpha + 2*d1_beta)), str(sp.simplify(d1_alpha + (N+1)*d1_beta - 1/N))]
out['correct satisfies linearised trace eqs'] = [str(sp.simplify(N*ap + 2*bp)), str(sp.simplify(ap + (N+1)*bp - 1/N))]

# (b) degree-4 open-index moment E[k_a k_b l_c l_d] in normal space of dim Nn
K11, K12, K22 = sp.symbols('K11 K12 K22')
t11, t12, t22 = sp.symbols('t11 t12 t22')
Kmat = sp.Matrix([[K11, K12], [K12, K22]]); Tm = sp.Matrix([[t11, t12/2], [t12/2, t22]])
X = sp.expand(1 - (sp.eye(2) - 2*Kmat*Tm).det())   # det(1-2KT) = 1 - X
def wishart_moment(a, b, c, order=None):
    """E[u^a v^b w^c] for Gram of two Gaussian vectors in R^nu, per-component covariance K."""
    n = a + b + c
    ser = sum(sp.rf(nu/2, j)*X**j/sp.factorial(j) for j in range(n+1))
    P = sp.Poly(sp.expand(ser), t11, t22, t12)
    return sp.expand(P.coeff_monomial(t11**a*t22**b*t12**c)*sp.factorial(a)*sp.factorial(b)*sp.factorial(c))
Euv = wishart_moment(1, 1, 0); Ew2 = wishart_moment(0, 0, 2)
out['Wishart E[uv]'] = str(sp.factor(Euv)); out['Wishart E[w^2]'] = str(sp.factor(Ew2))
res_b = {}
for Nn in (2, 3, 4):
    G = Nn*sp.Matrix([[Nn, 1, 1], [1, Nn, 1], [1, 1, Nn]])      # Gram of the three pairings (ab|cd),(ac|bd),(ad|bc)
    Wg = G.inv()
    # O(Nn) average of k_a k_b l_c l_d = sum_pi c_pi delta_pi with c = Wg <T, delta_sigma>; <T,.> = (uv, w^2, w^2)
    # then Wishart(nu) expectation of the invariants
    c_avg = [sp.factor(sum(Wg[i, j]*[Euv, Ew2, Ew2][j] for j in range(3))) for i in range(3)]
    # projector model: E[Q(x)Q] = alpha dd + beta(dd+dd) with alpha,beta at rank nu in Nn dims
    a_nu = alpha_r.subs({rho: nu, N: Nn}); b_nu = beta_r.subs({rho: nu, N: Nn})
    EQQ = [a_nu, b_nu, b_nu]        # coefficients on (ab|cd),(ac|bd),(ad|bc) of E[Q_ab Q_cd]
    def EQQ_perm(order):            # E[Q_xy Q_zw] for pairing (xy|zw) expressed on the basis
        base = {'ab|cd': 0, 'ac|bd': 1, 'ad|bc': 2}
        # E[Q_{p1p2} Q_{p3p4}] = alpha d_{p1p2} d_{p3p4} + beta(d_{p1p3}d_{p2p4} + d_{p1p4}d_{p2p3})
        p = order
        def key(x, y):
            s = ''.join(sorted(x)), ''.join(sorted(y)); s = sorted(s); return s[0]+'|'+s[1]
        v = [0, 0, 0]
        v[base[key(p[0]+p[1], p[2]+p[3])]] += a_nu
        v[base[key(p[0]+p[2], p[1]+p[3])]] += b_nu
        v[base[key(p[0]+p[3], p[1]+p[2])]] += b_nu
        return v
    # Wick: k_a k_b l_c l_d -> K11 K22 Q_ab Q_cd + K12^2 (Q_ac Q_bd + Q_ad Q_bc)
    v1 = EQQ_perm('abcd'); v2 = EQQ_perm('acbd'); v3 = EQQ_perm('adbc')
    c_proj = [sp.factor(K11*K22*v1[i] + K12**2*(v2[i] + v3[i])) for i in range(3)]
    res_b[Nn] = dict(avg_then_wishart=[str(x) for x in c_avg], projector_model=[str(x) for x in c_proj],
                     equal=all(sp.simplify(c_avg[i] - c_proj[i]) == 0 for i in range(3)))
out['degree4_open_index'] = res_b
s = json.dumps(out, indent=1, sort_keys=True)
print(s)
print('result sha256:', hashlib.sha256(s.encode()).hexdigest())
