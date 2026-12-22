"""
Track D: toy analogue of C4 (anomaly read from the plane remnant alone).
Input: X2 = plane remnant built only from 1/eps residues (vva_remnant2.py).
Recipe: find the covariant local term c0 = alpha eps(k1) + beta eps(k2) such that both vector
Ward identities hold for X2 + c0; then the anomaly of the vector-conserving local amplitude is
    Anom = -q_lam (X2 + c0)^{mu nu lam}.
Compare with the scheme-independent value Anom = 2M T_P^(2) = -8 pi^2 eps^{mu nu k1 k2}.
No finite part of any loop integral is used in the recipe.
Run: python3 vva_detector.py
"""
import sympy as sp, hashlib
import vva_remnant2 as R2
V = R2.V
X = R2.X
k1, k2, q = V.k1, V.k2, V.q
al, be = sp.symbols('alpha_c beta_c')
c0 = {key: sum(sp.LeviCivita(*key, s_)*(al*k1[s_] + be*k2[s_]) for s_ in range(4)) for key in X}
Y = {key: sp.expand(X[key] + c0[key]) for key in X}
eqs = []
for nu in range(4):
    for lam in range(4):
        eqs += sp.Poly(sp.expand(sum(k1[m]*Y[(m, nu, lam)] for m in range(4))), V.a1, V.a2, V.b1, V.b2).coeffs()
for mu in range(4):
    for lam in range(4):
        eqs += sp.Poly(sp.expand(sum(k2[n]*Y[(mu, n, lam)] for n in range(4))), V.a1, V.a2, V.b1, V.b2).coeffs()
sol = sp.solve([e for e in eqs if e != 0], [al, be], dict=True)
print('vector-WI fixing local term:', sol)
anom = {(mu, nu): sp.factor(sp.expand(-sum(q[l]*Y[(mu, nu, l)] for l in range(4)).subs(sol[0]))) for mu in range(4) for nu in range(4)}
target = {(mu, nu): sp.factor(2*V.M*V.TP[(mu, nu)]) for mu in range(4) for nu in range(4)}
print('anomaly from residues (nonzero):', {k: v for k, v in anom.items() if v != 0})
print('2M T_P^(2)         (nonzero):', {k: v for k, v in target.items() if v != 0})
ok = all(sp.simplify(anom[k] - target[k]) == 0 for k in anom)
print('MATCH:', ok)
canon = repr(sol) + '\n' + repr(sorted((k, str(v)) for k, v in anom.items() if v != 0)) + '\nMATCH=' + str(ok)
open('vva_detector.out', 'w').write(canon + '\n')
print('result sha256:', hashlib.sha256(canon.encode()).hexdigest())
