"""C3.3(ii) (track C): the theta/r Berezin integral of the nonminimal regulator reduces to (9+m)-form evaluations.

Lemma (Berezin reduction).  Let r range over an M-dimensional subspace R of the N-dimensional odd space, with
coordinates rho_j (r = sum rho_j e_j), ell_j(theta) = <e_j, theta>, and let w_1..w_{N-M} span the common kernel of
the ell_j and u_1..u_M satisfy ell_j(u_i) = delta_ij; B = [u | w].  For an integrand rho_J F(theta) (|J| = m,
F of theta-degree N-M+m with alternating coefficient form f):
   int d^M rho d^N theta  exp(-sum_j rho_j ell_j(theta)) rho_J F(theta)
       = (-1)^(MN) det(B)^-1 sigma(m) f(u_J, w_1, ..., w_{N-M}),
   sigma(m) = (-1)^((M-m) + (M-m)(M-m-1)/2 + (M-m) m),
with the convention int d rho_M..d rho_1 d theta_N..d theta_1 theta_1..theta_N rho_1..rho_M = 1.
(i)  verified against a brute-force Grassmann algebra in toy dimensions (all m, random data, exact);
(ii) 11D: for pure lbar, R = {r : (lbar gamma^a r) = 0} has dim 23 and its annihilator under <r,w> = r^T C w is
     W = span{G^a lbar}, dim 9 (exact, A's frame).  So int [dr] d^32 theta e^{-r theta} Omega needs exactly the
     theta^(9+m) component of the m-th r-power of Omega, evaluated on the 9 vectors G^a lbar plus m dual vectors u_J:
     this is what C0003_superfields' slot engine computes (cost 2^(9+m) per superfield, not 2^32).
(iii) the same lemma applies to the loop zero modes D^I with the CK regulator k((lambda D)S + (lambda g_ab D)S^ab)
     (eq. 3.11 of 1212.5175; measure lambda^7 d^9 D^I): the paired D-directions span{lambda, G^ab lambda} = T_lambda
     (dim 23, exact), so only the D^I 9-form survives, evaluated on the 9 normal covectors C G^a lambda.
(iv) selection rules on the pentagon maximal cut (counting, exact).
"""
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import itertools
import json
from fractions import Fraction
import numpy as np


# ------------------------------------------------------------------ minimal exact Grassmann algebra
def gmul(a, b):
    out = {}
    for ka, va in a.items():
        for kb, vb in b.items():
            if set(ka) & set(kb):
                continue
            merged = ka + kb
            inv = sum(1 for i in range(len(merged)) for j in range(i + 1, len(merged)) if merged[i] > merged[j])
            key = tuple(sorted(merged))
            out[key] = out.get(key, 0) + (-1) ** inv * va * vb
    return {k: v for k, v in out.items() if v != 0}


def gadd(a, b, s=1):
    out = dict(a)
    for k, v in b.items():
        out[k] = out.get(k, 0) + s * v
    return {k: v for k, v in out.items() if v != 0}


def lin(coeffs, offset=0):
    return {(offset + i,): Fraction(c) for i, c in enumerate(coeffs) if c}


def det(M):
    from sympy import Matrix
    return Fraction(int(Matrix(M).det().p), int(Matrix(M).det().q))


def form_eval(F, vecs):
    """Alternating form of the polynomial F (dict over sorted theta-index tuples) on column vectors vecs."""
    from sympy import Matrix
    n = len(vecs)
    tot = Fraction(0)
    for I, c in F.items():
        if len(I) != n:
            continue
        M = Matrix([[vecs[k][i] for k in range(n)] for i in I])
        d = M.det()
        tot += c * Fraction(int(d.p), int(d.q))
    return tot


def toy_check(N=7, M=4, trials=12, seed=5):
    from sympy import Matrix
    rng = np.random.default_rng(seed)
    results = []
    for t in range(trials):
        m = int(rng.integers(0, M + 1))
        ell = [[int(x) for x in rng.integers(-3, 4, N)] for _ in range(M)]
        L = Matrix(ell)
        if L.rank() < M:
            continue
        # exponential prod_j (1 - rho_j ell_j(theta)); theta indices 0..N-1, rho indices N..N+M-1
        ex = {(): Fraction(1)}
        for j in range(M):
            term = gmul({(N + j,): Fraction(1)}, lin(ell[j]))
            ex = gmul(ex, gadd({(): Fraction(1)}, term, -1))
        J = tuple(sorted(rng.choice(M, m, replace=False).tolist()))
        rhoJ = {tuple(N + j for j in J): Fraction(1)}
        deg = N - M + m
        F = {}
        for _ in range(6):
            I = tuple(sorted(rng.choice(N, deg, replace=False).tolist()))
            F[I] = F.get(I, 0) + Fraction(int(rng.integers(-5, 6)))
        F = {k: v for k, v in F.items() if v}
        X = gmul(gmul(ex, rhoJ), F)
        brute = X.get(tuple(range(N + M)), Fraction(0))
        # adapted basis
        ker = L.nullspace()
        Wv = [[Fraction(int(x.p), int(x.q)) for x in v] for v in ker]
        # u_i with ell_j(u_i) = delta_ij: solve [L; K^T-complement]; use pseudo-solution via augmenting with kernel rows
        A = Matrix(ell + [list(v) for v in ker])           # N x N invertible: rows ell_j then kernel vectors as rows
        Ainv = A.inv()
        U = [[Fraction(int(Ainv[i, j].p), int(Ainv[i, j].q)) for i in range(N)] for j in range(M)]   # columns j < M
        B = Matrix([[*(U[j][i] for j in range(M)), *(Wv[k][i] for k in range(len(Wv)))] for i in range(N)])
        dB = Fraction(int(B.det().p), int(B.det().q))
        sigma = (-1) ** ((M - m) + (M - m) * (M - m - 1) // 2 + (M - m) * m)
        formula = (-1) ** (M * N) / dB * sigma * form_eval(F, [U[j] for j in J] + Wv)
        results.append(dict(m=m, brute=str(brute), formula=str(formula), equal=bool(brute == formula)))
    return results


# ------------------------------------------------------------------ 11D facts in A's frame
def eleven_d(seed=7):
    import C0003_superfields as SF
    from flint import fmpq_mat
    rng = np.random.default_rng(seed)
    out = []
    for _ in range(3):
        lb = SF.randpure(rng)
        cons = np.array([lb.dot(SF.C).dot(SF.G[a]) for a in SF.AX], dtype=np.int64)       # rows: r -> (lb g^a r)
        rank_cons = fmpq_mat(cons.tolist()).rank()
        Wfull = np.array([SF.G[a].dot(lb) for a in SF.AX], dtype=np.int64)               # rows G^a lb
        rank_W = fmpq_mat(Wfull.tolist()).rank()
        # annihilation: (lb g^a r) = r^T C G^b lb up to symmetry: check  <r,w> = r^T C (G^b lb) = (lb C G^b r)
        sym = all(bool((SF.C.dot(SF.G[b]).T == SF.C.dot(SF.G[b])).all()) for b in SF.AX)
        # R basis = kernel of cons; check r^T C G^b lb = 0
        from A0016_geometry import kernel
        Rb = kernel(cons.tolist(), 32)
        ann = all(sum(Fraction(r[i]) * int((SF.C.dot(SF.G[b]).dot(lb))[i]) for i in range(32)) == 0 for r in Rb for b in SF.AX)
        # null 2-plane: lb g^ab lb has rank 2 (decomposable), consistent with dim W = 11 - 2
        two = np.array([[lb.dot(SF.C).dot(SF.G[a]).dot(SF.G[b]).dot(lb) if a != b else 0 for b in SF.AX] for a in SF.AX])
        # D^I side (CK regulator k((lambda D)S + (lambda g_ab D)S^ab)): the paired D-directions span{lam, G^ab lam}
        lam = SF.randpure(rng)
        vecs = [lam] + [SF.G[a].dot(SF.G[b]).dot(lam) for a, b in itertools.combinations(SF.AX, 2)]
        rank_paired = fmpq_mat([list(map(int, v)) for v in vecs]).rank()
        tang = 32 - fmpq_mat([list(map(int, lam.dot(SF.C).dot(SF.G[a]))) for a in SF.AX]).rank()
        normal = [SF.C.dot(SF.G[a]).dot(lam) for a in SF.AX]
        rank_normal = fmpq_mat([list(map(int, v)) for v in normal]).rank()
        ann_D = all(int(v.dot(nv)) == 0 for v in vecs for nv in normal)
        out.append(dict(rank_constraints=rank_cons, dim_R=len(Rb), dim_W=rank_W, CG_symmetric=sym,
                        R_annihilates_W=ann, rank_lbar_two_form=fmpq_mat(two.tolist()).rank(),
                        DI_paired_span_rank=rank_paired, cone_tangent_dim=tang, DI_saturation_covectors_C_G_lam_rank=rank_normal,
                        DI_paired_annihilate_saturation_covectors=ann_D))
    return out


# ------------------------------------------------------------------ selection rules on the pentagon maximal cut
def selection_rules():
    """theta-saturation at a tree corner <B (R^a U1)(R^b U2) U3> (CK cubic vertex on three on-shell legs), exact counts.
    Budget: theta-degree 9 + rho (lemma), rho = number of r's.  Each D_alpha = d_alpha - 1/2 (g theta)_alpha k lowers or
    raises the theta-degree by one.  Minimal orders: flux U 3 (also Q Lambda_s = U_3(p^s)), gravitino U 4 (U_3 = 0 for psi)."""
    R = {'R0': (0, 0), 'R1': (1, 1), 'R2': (0, 2)}       # (D count, r count), Karlsson 4.4b
    rows = []
    for (na, a), (nb, b) in itertools.combinations_with_replacement(R.items(), 2):
        rho = a[1] + b[1]
        nD = a[0] + b[0]
        need = 9 + rho
        for legs, mins in (('flux or Q Lambda_s, psi, psi', (3, 4, 4)),):
            lowest = sum(mins) - nD
            rows.append(dict(R=(na, nb), rho=rho, D=nD, legs=legs, theta_needed=need, lowest_supplied=lowest,
                             vanishes=bool(lowest > need), parity_ok=bool((sum(mins) + nD - need) % 2 == 0)))
    return dict(rule='theta budget 9+rho; vanishes if the lowest supplied theta-degree exceeds the budget', corners=rows)


def main():
    res = dict(toy_lemma=toy_check(), eleven_d=eleven_d(), selection_rules=selection_rules())
    res['toy_lemma_all_equal'] = all(r['equal'] for r in res['toy_lemma'])
    return res


if __name__ == '__main__':
    r = main()
    print(json.dumps(r, indent=1))
    json.dump(r, open('C0003-saturation.json', 'w'), indent=1)
