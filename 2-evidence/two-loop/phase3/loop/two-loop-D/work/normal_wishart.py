"""
Track D: independent check of the S3 normal-Wick multiplier (TWO-LOOP-PROOFS, "Cost of the normal
tensor operation") and of the two-loop N = 1 obstruction.
Two transverse loop vectors x_1..x_nu iid N(0,K) in nu dimensions; Gram G = sum x x^T (u=G11, v=G22, w=G12).
Moment generating function E[exp(tr(J G))] = det(1 - 2 K J)^(-nu/2), J symmetric 2x2.
(1) On GL2 highest vectors u^(l1-l2) (uv-w^2)^l2 the moment is c(nu) * K11^(l1-l2) det(K)^l2 with
    c(nu) = 2^h (nu/2)_{l1} ((nu-1)/2)_{l2}, and 2 d/dnu log c at nu=2 = H_{l1} + 2 sum_{a<=l2} 1/(2a-1).
(2) N = 1: the pointwise Gram relation uv - w^2 = 0 holds for genuine one-dimensional vectors, but
    any Wishart continuation nu = 1 - 2 eps gives E[uv - w^2] = nu(nu-1) det K = -2 eps (1 - 2 eps) det K,
    which an overall 1/eps pole turns into a finite non-Ward term.
Run: python3 normal_wishart.py
"""
import sympy as sp, hashlib
nu, eps = sp.symbols('nu epsilon')
k11, k12, k22 = sp.symbols('k11 k12 k22')
j11, j12, j22 = sp.symbols('j11 j12 j22')
K = sp.Matrix([[k11, k12], [k12, k22]])
J = sp.Matrix([[j11, j12/2], [j12/2, j22]])   # tr(J G) = j11 u + j12 w + j22 v
Mgf = (sp.eye(2) - 2*K*J).det()**(-nu/2)
def moment(a, b, c):
    """E[u^a w^b v^c] symbolically in nu"""
    expr = Mgf
    expr = sp.diff(expr, j11, a) if a else expr
    expr = sp.diff(expr, j12, b) if b else expr
    expr = sp.diff(expr, j22, c) if c else expr
    return sp.factor(sp.simplify(expr.subs({j11: 0, j12: 0, j22: 0})))
def E_poly(P):
    """expectation of a polynomial in u, v, w"""
    u, v, w = sp.symbols('u v w')
    Pp = sp.Poly(sp.expand(P(u, v, w)), u, w, v)
    return sp.factor(sp.simplify(sum(co*moment(*mon) for mon, co in Pp.terms())))
res = []
ok = True
for l1 in range(0, 4):
    for l2 in range(0, l1+1):
        h = l1 + l2
        if h == 0: continue
        val = E_poly(lambda u, v, w: u**(l1-l2)*(u*v - w**2)**l2)
        c = 2**h*sp.rf(nu/2, l1)*sp.rf((nu-1)/2, l2)
        target = c*k11**(l1-l2)*(k11*k22 - k12**2)**l2
        same = sp.simplify(val - target) == 0
        mult = sp.simplify(2*sp.diff(sp.log(c), nu).subs(nu, 2))
        formula = sp.harmonic(l1) + 2*sum(sp.Rational(1, 2*a-1) for a in range(1, l2+1))
        same2 = sp.simplify(mult - formula) == 0
        ok = ok and same and same2
        res.append(((l1, l2), same, str(mult), same2))
        print('type', (l1, l2), 'moment formula ok:', same, ' multiplier', mult, '= H+2sum:', same2)
gram = E_poly(lambda u, v, w: u*v - w**2)
n1 = sp.factor(sp.expand(gram.subs(nu, 1 - 2*eps)))
print('E[uv-w^2] =', gram, ';  at nu = 1-2eps:', n1)
ok = ok and sp.simplify(gram - nu*(nu-1)*(k11*k22-k12**2)) == 0
print('ALL OK:', ok)
canon = repr(res) + '\n' + str(gram) + '\n' + str(n1) + '\nOK=' + str(ok)
open('normal_wishart.out', 'w').write(canon + '\n')
print('result sha256:', hashlib.sha256(canon.encode()).hexdigest())
