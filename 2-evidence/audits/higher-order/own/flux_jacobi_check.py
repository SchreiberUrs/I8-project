#!/usr/bin/env python3
"""Independent check (audit-higher-order, own code) of the order-four Jacobi polynomial of the
exploratory strict-plane flux model (exploratory/moyal/MOYAL.md, M1):
   [e_k, e_l] = B(det(k,l)) e_{k+l},   B(u) = sum_n p_n u^(2n+1)   (t-grading: p_n ~ t^(2n)),
with plane momenta k,l,m in Q^2 (symbolic components). Computed from the vectors themselves:
   J(k,l,m) = [e_k,[e_l,e_m]] + [e_l,[e_m,e_k]] + [e_m,[e_k,e_l]]  (coefficient of e_{k+l+m}).
Checks:
 1. order-2 and order-3 parts against MOYAL.md: J2 = c*Delta*(10 p2 - 3 p1^2), J3 = c*Delta*Q*(7 p3 - p1 p2);
 2. order-4 part J4 with p = (1,1,3/10,3/70,1/280) vanishes identically; J4 = 0 forces p4 uniquely;
 3. the three groups p0p4, p1p3, p2^2 at determinant fixture (det(l,m),det(m,k),det(k,l)) = (1,2,3), both
    orientations, compared with the claim's 351/5, -36/5, -63;
 4. all orders: with B(u) = sinh(t u)/t the Jacobiator vanishes identically (exponential identity),
    so the order-n screen passes automatically for every n once p_n = t^(2n)/(2n+1)!.
"""
import sympy as sp

k1, k2, l1, l2, m1, m2 = sp.symbols('k1 k2 l1 l2 m1 m2')
P = sp.symbols('p0:6')
t = sp.symbols('t')

def det(a, b):
    return a[0]*b[1] - a[1]*b[0]

k, l, m = (k1, k2), (l1, l2), (m1, m2)
def add(a, b):
    return (a[0]+b[0], a[1]+b[1])

def Bn(u, n):
    return P[n]*u**(2*n+1)

def jacobi_order(N):
    """t^(2N) part of the Jacobiator: sum over i+j=N of inner p_i, outer p_j."""
    tot = 0
    for (a, b, c) in [(k, l, m), (l, m, k), (m, k, l)]:
        inner = det(b, c)
        outer = det(a, add(b, c))
        for i in range(N+1):
            j = N - i
            tot += Bn(inner, i)*Bn(outer, j)
    return sp.expand(tot)

x, y, z = sp.symbols('x y z')  # x = det(l,m), y = det(m,k), z = det(k,l)
Delta = x*y*z*(x-y)*(x-z)*(y-z)
Qf = 3*(x**2+y**2+z**2) - 2*(x*y+x*z+y*z)

def to_xyz(expr):
    """express a polynomial in k,l,m that depends only on the three determinants via x,y,z.
    Uses the substitution k=(1,0)*a..., a generic parametrisation: k=(k1,0), l=(l1,l2), m=(m1,m2)
    is not enough in general; instead verify by matching on a generic rational family."""
    return expr

def check_identity(expr_klm, expr_xyz, trials=6):
    import random
    rng = random.Random(7)
    for _ in range(trials):
        vals = {s: sp.Rational(rng.randint(-9, 9), rng.randint(1, 5)) for s in (k1, k2, l1, l2, m1, m2)}
        xv = det((vals[l1], vals[l2]), (vals[m1], vals[m2]))
        yv = det((vals[m1], vals[m2]), (vals[k1], vals[k2]))
        zv = det((vals[k1], vals[k2]), (vals[l1], vals[l2]))
        lhs = expr_klm.subs(vals)
        rhs = expr_xyz.subs({x: xv, y: yv, z: zv})
        if sp.simplify(lhs - rhs) != 0:
            return False
    return True

results = []
def rep(name, ok):
    results.append((name, ok)); print(('PASS ' if ok else 'FAIL ') + name)

# The cyclic Jacobiator in x,y,z: det(a, b+c) = det(a,b)+det(a,c); for (k,l,m): det(k,l)+det(k,m) = z - y
def J_xyz(N):
    tot = 0
    for (inner, outer) in [(x, z - y), (y, x - z), (z, y - x)]:
        for i in range(N+1):
            tot += P[i]*inner**(2*i+1)*P[N-i]*outer**(2*(N-i)+1)
    return sp.expand(tot)

for N in range(0, 5):
    rep('J%d(k,l,m) equals cyclic x,y,z form (6 rational samples)' % N, check_identity(jacobi_order(N), J_xyz(N)))

J0, J1, J2, J3, J4 = [J_xyz(N) for N in range(5)]
rep('J0 == 0 identically', J0 == 0)
rep('J1 == 0 identically', J1 == 0)
r2 = sp.cancel(J2.subs(P[0], 1)/(Delta*(10*P[2]-3*P[1]**2)))  # p0 = 1 normalisation
rep('J2|p0=1 = const * Delta*(10 p2 - 3 p1^2) [MOYAL.md], const = %s' % r2, r2.is_number)
r3 = sp.cancel(J3.subs(P[0], 1)/(Delta*Qf*(7*P[3]-P[1]*P[2])))  # p0 = 1 normalisation
rep('J3|p0=1 = const * Delta*Q*(7 p3 - p1 p2) [MOYAL.md], const = %s' % r3, r3.is_number)

pvals = {P[0]: 1, P[1]: 1, P[2]: sp.Rational(3, 10), P[3]: sp.Rational(3, 70), P[4]: sp.Rational(1, 280)}
rep('sinh(tz)/t at t^2=6 gives p = 1,1,3/10,3/70,1/280',
    all(sp.Rational(6)**n/sp.factorial(2*n+1) == pvals[P[n]] for n in range(5)))
J4v = sp.expand(J4.subs(pvals))
rep('J4 vanishes identically at p = (1,1,3/10,3/70,1/280)', J4v == 0)
# uniqueness of p4 given p0..p3
J4p = sp.Poly(sp.expand(J4.subs({P[0]: 1, P[1]: 1, P[2]: sp.Rational(3, 10), P[3]: sp.Rational(3, 70)})), x, y, z)
eqs = [c for c in J4p.coeffs()]
sol = sp.solve(eqs, P[4], dict=True)
rep('J4 = 0 (all %d monomial equations) forces p4 = %s uniquely' % (len(eqs), sol), sol == [{P[4]: sp.Rational(1, 280)}])
# factorisation of J4 in general
J4f = sp.factor(J4)
print('   J4 factorised (general p):', J4f)
# fixture terms
def groups(sign_outer):
    vals = {}
    for i in range(5):
        tot = 0
        for (inner, outer) in [(x, z - y), (y, x - z), (z, y - x)]:
            tot += inner**(2*i+1)*(sign_outer*outer)**(2*(4-i)+1)
        vals[i] = tot.subs({x: 1, y: 2, z: 3})
    g = {'p0p4': (vals[0]+vals[4])*pvals[P[0]]*pvals[P[4]],
         'p1p3': (vals[1]+vals[3])*pvals[P[1]]*pvals[P[3]],
         'p2^2': vals[2]*pvals[P[2]]**2}
    return vals, g
for s in (+1, -1):
    vals, g = groups(s)
    print('   orientation %+d: ordered terms %s; groups %s; sum %s' % (s, [vals[i] for i in range(5)], g, sum(g.values())))
vals_m, g_m = groups(-1)
rep("fixture (1,2,3), agent's orientation (outer det reversed): p2^2 = 351/5, p1p3 = -36/5, p0p4 = -63",
    g_m == {'p0p4': -63, 'p1p3': sp.Rational(-36, 5), 'p2^2': sp.Rational(351, 5)})
vals_p, g_p = groups(+1)
rep('fixture (1,2,3), natural orientation [e_k,[e_l,e_m]]: same values with opposite overall sign',
    all(g_p[k_] == -g_m[k_] for k_ in g_p))
# all orders: sinh
S = sp.sinh
tot = sum(S(t*inner)*S(t*outer) for (inner, outer) in [(x, z - y), (y, x - z), (z, y - x)])
allord = sp.simplify(sp.expand(tot.rewrite(sp.exp)))
rep('all orders: sum_cyc sinh(t x) sinh(t(z-y)) == 0 identically', allord == 0)
# and the same with sin (Moyal)
tot2 = sum(sp.sin(t*inner)*sp.sin(t*outer) for (inner, outer) in [(x, z - y), (y, x - z), (z, y - x)])
rep('all orders: sum_cyc sin(t x) sin(t(z-y)) == 0 identically', sp.simplify(sp.expand(tot2.rewrite(sp.exp))) == 0)
# order-three analogue: J3 at sinh values vanishes too (the same screen passes at order three,
# where the classical theory IS obstructed)
rep('order-three analogue: J3 = 0 at sinh values (screen also passes at order three)',
    sp.expand(J3.subs(pvals)) == 0)
n = sum(1 for _, r in results if r)
print('\nSUMMARY: %d/%d checks passed' % (n, len(results)))
