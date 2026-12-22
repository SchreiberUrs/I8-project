"""G3b audit: exact toy-model checks of the linear algebra behind the A12 row (G3b.1), B8's F and the
P2 projector (G3b.1), B9.3's coset formula, its pivot-free variant and the D0 factorization (G3b.2),
and A13's reordered (bounded-support) row (G3b.3). Random rational instances, fixed seeds, exact arithmetic.
Usage: python3 -B g3b_linalg.py <out.json>
"""
import sys, json, random
import sympy as sp

out = {}
def rmat(rng, r, c, lo=-3, hi=3):
    return sp.Matrix(r, c, lambda i, j: sp.Integer(rng.randint(lo, hi)))
def first_indep_rows(A):
    rows = []; cur = sp.zeros(0, A.cols)
    for i in range(A.rows):
        T = cur.col_join(A.row(i))
        if T.rank() > cur.rows if cur.rows else A.row(i).rank() > 0:
            if T.rank() == len(rows) + 1:
                rows.append(i); cur = T
    return rows
def first_indep_cols(A):
    return first_indep_rows(A.T)

# ---------- (a) A12 determinantal row and A13 reordering ----------
def a12_trial(seed, perturb=False):
    rng = random.Random(seed)
    d, k, m = 12, 5, 9                       # cochain dim, boundary columns, lower rows
    L = rmat(rng, m, 7) * rmat(rng, 7, d)     # rank-7 lower observations on a 12-dim cochain space
    Kl = L.nullspace()
    B = rmat(rng, d, 3); B = B.row_join(B[:, 0] + Kl[0]).row_join(Kl[1])   # D=[LB|LO] rank 4, 2-dim kernel
    O = rmat(rng, d, 1)
    D = (L*B).row_join(L*O)
    c = sp.Rational(7, 3)
    y0 = rmat(rng, 1, m)
    t = y0 * D                                # rows of t in rowspace(D)  <=> ker D in ker t
    if perturb:
        t = t + D.nullspace()[0].T            # now ker D is NOT inside ker t
    # choose upper R with R B = t[:k], R O = t[k] + c  (solve for R, d large)
    Aeq = B.row_join(O).T                     # (k+1) x d
    rhs = sp.Matrix([list(t[:k]) + [t[k] + c]])
    R = Aeq.gauss_jordan_solve(rhs.T)[0].T
    R = R.subs({s: 0 for s in R.free_symbols})
    I = first_indep_rows(D); DI = D.extract(I, list(range(D.cols)))
    J = first_indep_cols(DI); DIJ = DI.extract(list(range(len(I))), J)
    tJ = t.extract([0], J)
    def f(Z): return ((R*Z)[0] - (tJ * DIJ.inv() * L.extract(I, list(range(d))) * Z)[0]) / c
    vals = [f(B[:, j]) for j in range(k)] + [f(O)]
    return dict(rank_D=D.rank(), kernel_dim=len(D.nullspace()), I=I, J=J,
                f_on_boundaries=[str(x) for x in vals[:k]], f_on_O=str(vals[k])), (R, L, I, J, tJ, DIJ, c, D, B, O, t)
res_ok, data = a12_trial(1)
out['a12_row_consistent'] = res_ok
res_bad, _ = a12_trial(1, perturb=True)
out['a12_row_when_kernel_inclusion_fails'] = res_bad
# reordering: select a maximal independent set of rows in a different order (as in A13.1 item 3)
R, L, I, J, tJ, DIJ, c, D, B, O, t = data
order = list(range(D.rows))[::-1]
Drev = D.extract(order, list(range(D.cols)))
I2 = [order[i] for i in first_indep_rows(Drev)]
DI2 = D.extract(I2, list(range(D.cols))); J2 = first_indep_cols(DI2)
y2 = t.extract([0], J2) * DI2.extract(list(range(len(I2))), J2).inv()
def f2(Z): return ((R*Z)[0] - (y2 * L.extract(I2, list(range(L.cols))) * Z)[0]) / c
def f1(Z): return ((R*Z)[0] - (tJ * DIJ.inv() * L.extract(I, list(range(L.cols))) * Z)[0]) / c
rng = random.Random(99); Z = rmat(rng, L.cols, 1)
out['a13_reordered_row'] = dict(I2=I2, on_boundaries=[str(f2(B[:, j])) for j in range(B.cols)], on_O=str(f2(O)),
                               f1_on_random_Z=str(f1(Z)), f2_on_random_Z=str(f2(Z)))

# ---------- (b) B8 characteristic-polynomial functional equals the P2 projector functional ----------
def b8_trial(seed):
    rng = random.Random(seed)
    nobs, k = 10, 6
    M = rmat(rng, nobs, k); M[:, 5] = M[:, 0] - M[:, 1]      # dependent column: rank 5
    o = rmat(rng, nobs, 1)
    X = sp.symbols('X')
    cp = sp.Poly((M.T*M).charpoly(X).as_expr(), X)
    a = min(m[0] for m in cp.monoms())                        # strip X^a
    h = sp.Poly(sp.expand(cp.as_expr() / X**a), X)
    MMt = M*M.T; Hm = sp.zeros(nobs, nobs); Pw = sp.eye(nobs)
    coeffs = h.all_coeffs()[::-1]
    for cfi in coeffs:
        Hm += cfi*Pw; Pw = Pw*MMt
    w = Hm*o
    F = w.T / (w.T*o)[0]
    Bc = M.extract(list(range(nobs)), first_indep_cols(M))
    P = sp.eye(nobs) - Bc*(Bc.T*Bc).inv()*Bc.T
    fP2 = (o.T*P) / (o.T*P*o)[0]
    return dict(rank_M=M.rank(), F_equals_P2_projector_row=(F - fP2).is_zero_matrix,
                F_kills_M=(F*M).is_zero_matrix, F_on_o=str((F*o)[0]), w_equals_h0_times_Po=(w - h.eval(0)*P*o).is_zero_matrix)
out['b8_vs_p2'] = [b8_trial(s) for s in (2, 3)]

# ---------- (c) B9.3 coset formula and pivot-free G(t) variant ----------
def coset_trial(seed, consistent=True):
    rng = random.Random(seed)
    p, mM, nN = 8, 6, 5
    M = rmat(rng, mM, p); M[5, :] = M[0, :] + M[1, :]; M[4, :] = 2*M[2, :]      # rank 4
    N = rmat(rng, nN, p); N[4, :] = N[0, :] - M[3, :]
    C0 = rmat(rng, p, 1)
    o = M*C0 if consistent else M*C0 + sp.Matrix([0, 0, 0, 0, 0, 1])
    K = M.col_join(N).col_join(sp.eye(p))
    y = o.col_join(sp.zeros(nN + p, 1))
    Jr = first_indep_rows(K); KJ = K.extract(Jr, list(range(p))); yJ = y.extract(Jr, [0])
    Cs = KJ.inv()*yJ
    cramer = []
    for i in range(nN):
        big = KJ.row_join(yJ).col_join(N.row(i).row_join(sp.zeros(1, 1)))
        cramer.append(-big.det()/KJ.det() == (N.row(i)*Cs)[0])
    r = dict(M_Cstar_equals_o=(M*Cs - o).is_zero_matrix, cramer_formula_matches=all(cramer),
             N_Cstar_minus_N_C0_in_N_kerM=None)
    if consistent:
        kerM = M.nullspace(); NK = sp.Matrix.hstack(*[N*v for v in kerM])
        diff = N*(Cs - C0)
        r['N_Cstar_minus_N_C0_in_N_kerM'] = NK.rank() == NK.row_join(diff).rank()
        # pivot-free variant: det G(t) and bordered determinants as exact polynomials via interpolation
        deg = 2*p + 2
        ts = [sp.Rational(j + 1, 1) for j in range(deg + 1)]
        def coeffs_of(fun):
            vals = [fun(tv) for tv in ts]
            V = sp.Matrix(len(ts), len(ts), lambda a, b: ts[a]**b)
            return list(V.LUsolve(sp.Matrix(vals)))
        def Gt(tv): return M.T*M + tv*N.T*N + tv**2*sp.eye(p)
        cdet = coeffs_of(lambda tv: Gt(tv).det(method='bareiss'))
        h = next(j for j, cc in enumerate(cdet) if cc != 0)
        r['h_order'] = h; r['h_formula'] = 2*p - M.rank() - M.col_join(N).rank()
        lead = cdet[h]
        pf = []
        for i in range(nN):
            cb = coeffs_of(lambda tv: -(Gt(tv).row_join(M.T*o).col_join(N.row(i).row_join(sp.zeros(1, 1)))).det(method='bareiss'))
            assert all(cb[j] == 0 for j in range(h))
            pf.append(cb[h]/lead)
        kerM = M.nullspace()
        # hierarchical minimiser: M C = o, then min |N C|^2, then min |C|^2
        Kb = sp.Matrix.hstack(*kerM)
        # minimise |N(C0 + Kb a)|^2 : normal equations (Kb^T N^T N Kb) a = -Kb^T N^T N C0
        A1 = Kb.T*N.T*N*Kb; b1 = -Kb.T*N.T*N*C0
        sol, params = A1.gauss_jordan_solve(b1)
        # remaining freedom: a = a_p + T*params ; minimise |C0 + Kb a|^2 over params
        if params.shape[0]:
            Tm = sol.jacobian(params); ap = sol.subs({q: 0 for q in params})
            base = C0 + Kb*ap; W = Kb*Tm
            z = (W.T*W).inv()*(-W.T*base) if W.rank() == W.cols else (W.T*W).pinv()*(-W.T*base)
            Cmin = base + W*z
        else:
            Cmin = C0 + Kb*sol
        r['pivot_free_equals_hierarchical_min_norm'] = all(sp.simplify(pf[i] - (N.row(i)*Cmin)[0]) == 0 for i in range(nN))
        r['pivot_free_same_coset_as_lexicographic'] = NK.rank() == NK.row_join(sp.Matrix(pf) - N*Cs).rank()
    return r
out['b9_coset'] = [coset_trial(5), coset_trial(6)]
out['b9_coset_inconsistent_source'] = coset_trial(5, consistent=False)

# ---------- (d) factorisation g = (g R) D0 when ker D0 is inside ker g, and its failure otherwise ----------
rng = random.Random(7)
dim = 9
D0 = rmat(rng, 4, dim)
Rinv = D0.T*(D0*D0.T).inv()                  # a rational right inverse on im D0 (D0 has full row rank)
u = rmat(rng, 1, 4); g = u*D0                # ker D0 subset ker g
Zs = [rmat(rng, dim, 1) for _ in range(3)]
out['d0_factorisation_holds'] = all(((g*Rinv)*D0*Zz - g*Zz).is_zero_matrix for Zz in Zs)
kv = D0.nullspace()[0]; g_bad = g + kv.T  # g_bad does not vanish on ker D0
out['d0_factorisation_fails_if_kerD0_not_in_kerg'] = not all(((g_bad*Rinv)*D0*Zz - g_bad*Zz).is_zero_matrix for Zz in Zs)
json.dump(out, open(sys.argv[1], 'w'), indent=1, default=str)
print(json.dumps(out, indent=1, default=str))
