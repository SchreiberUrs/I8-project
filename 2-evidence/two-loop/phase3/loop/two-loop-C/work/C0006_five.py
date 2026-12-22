"""C6.2(i) (track C): five plane-wave externals with different null momenta in the 32-theta superspace, their
Berezin integral as one bordered Pfaffian, and an exact supersymmetry Ward identity as a check (all mod P).

Momenta (over F_P, metric eta from {G_a, G_b} = 2 eta_ab): k_1..k_5 null with sum 0.  Frames: S_i = sigma Gamma(v) Gamma(w)
with v = k0 - k_i, w orthogonal to k_i, so that S_i^T K(k0) S_i = K(k_i), K(k) = C Gamma(k)  (checked exactly).
Externals: Psi_i(theta, lambda) = X_{T_i}(S_i theta, S_i lambda), X_T = q-descendant of the q-vacuum at k0; then
Q_i Psi_i = 0 and q^{(i)} covariance follow from S_i^T K(k0) S_i = K(k_i).  Each X_T = c l(xi) exp(1/2 xi.M.xi) in the
16 odd xi-coordinates (C0006_pfaff.gauss_form); in theta-coordinates the rows/matrices are pulled back by E_i = S_i[ODD, :].
Gaussian Q-closure criterion (checked for each external): with Q_i = lambda.(d - K_i theta/2),
    Q_i (c (l.theta) e^Q) = c [ (lambda.l) - (l.theta)(lambda^T (M - K_i/2) theta) ] e^Q,   Q_i (c e^Q) = c (lambda^T (M - K_i/2) theta) e^Q.
BRST Ward identity: sum_i Q_i acts on Psi_1...Psi_5 as lambda.d (sum K_i = 0); lambda.d is acyclic on Lambda(C^32),
    so int d^32 theta Psi_1 ... Psi_5 = 0 (checked; control: a perturbed M_1 gives a nonzero value).
SUSY Ward identity (total derivative, sum K_i = 0):  for u with u_a = 0,
    sum_i (-1)^{p_<i} int d^32 theta (u.theta) Psi_1 ... (q^{(i)}_a Psi_i) ... Psi_5 = 0,
with q_a (c l.theta e^Q) = c [ l_a - (l.theta) ((M + K/2) theta)_a ] e^Q   and   q_a (c e^Q) = c ((M + K/2) theta)_a e^Q.
"""
import os as _os, sys
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import json, time
import numpy as np
from flint import nmod_mat
import C0006_halfsusy11 as H
import C0002_kernels as K0
from C0006_vacclass import cone_points
import C0006_phi as F
from C0006_pfaff import Gr, gauss_form, berezin_pf

P = H.P
inv = lambda a: pow(int(a) % P, P - 2, P)
G = [g.astype(np.int64) for g in K0.G]
C = K0.C.astype(np.int64)
ETA = np.array([[int(round(((G[a] @ G[b] + G[b] @ G[a]) // 2)[0, 0])) for b in range(11)] for a in range(11)])
ODD = list(range(1, 32, 2))


def dot(u, v):
    return int(np.array(u, dtype=object) @ ETA.astype(object) @ np.array(v, dtype=object)) % P


def Gam(v):
    return sum(int(v[a]) % P * G[a] for a in range(11)) % P


def Kof(k):
    return C.dot(Gam(k)) % P


def sqrt_mod(a):
    a %= P
    if a == 0:
        return 0
    if pow(a, (P - 1) // 2, P) != 1:
        return None
    # Tonelli-Shanks
    q, s = P - 1, 0
    while q % 2 == 0:
        q //= 2; s += 1
    z = 2
    while pow(z, (P - 1) // 2, P) != P - 1:
        z += 1
    m, c, t, r = s, pow(z, q, P), pow(a, q, P), pow(a, (q + 1) // 2, P)
    while t != 1:
        i, t2 = 0, t
        while t2 != 1:
            t2 = t2 * t2 % P; i += 1
        b = pow(c, 1 << (m - i - 1), P)
        m, c, t, r = i, b * b % P, t * b * b % P, r * b % P
    return r


def matmul(A, B):
    """exact mod-P product of int64 matrices (entries < P, n <= 32)."""
    return (A.astype(object).dot(B.astype(object)) % P).astype(np.int64)


if __name__ == '__main__':
    t0 = time.time()
    rng = np.random.default_rng(20261120)
    k0 = np.zeros(11, dtype=np.int64); k0[0] = 1; k0[5] = 1
    assert dot(k0, k0) == 0
    K0m = Kof(k0)
    assert np.all((K0m - F.Kmat()) % P == 0)

    def null_from(u):
        return (u - (dot(u, u) * inv(2 * dot(u, k0)) % P) * k0) % P

    ks = [null_from(rng.integers(0, P, 11)) for _ in range(3)]
    A = (-sum(ks)) % P
    n_ = null_from(rng.integers(0, P, 11))
    t = dot(A, A) * inv(2 * dot(A, n_)) % P
    ks += [(t * n_) % P, (A - t * n_) % P]
    assert all(dot(k, k) == 0 for k in ks) and np.all(sum(ks) % P == 0)
    frames = []
    for k in ks:
        v = (k0 - k) % P
        while True:
            r_, m_ = rng.integers(0, P, 11), rng.integers(0, P, 11)
            w = (r_ - (dot(r_, k) * inv(dot(m_, k)) % P) * m_) % P
            sc = dot(v, v) * dot(w, w) % P
            sg = sqrt_mod(inv(sc)) if sc else None
            if sg:
                break
        S = (sg * matmul(Gam(v), Gam(w))) % P
        assert np.all((matmul(matmul(S.T, K0m), S) - Kof(k)) % P == 0)
        frames.append(S)
    print('momenta and frames ok', round(time.time() - t0, 1), flush=True)
    lam = cone_points(1, 515)[0]
    d = json.load(open('C0006-phi%s.json' % H.SUF))
    terms = [((tuple(S), tuple(m)), c) for S, m, c in d['phi']]
    labels = [(), (0,), (1, 4, 7), (2, 5), (3,)]            # r = 1, 0, 0, 1, 0 (checked below)
    g = Gr(16)
    E32 = np.eye(32, dtype=np.int64)
    ext = []
    for S, T in zip(frames, labels):
        li = matmul(S, lam.reshape(32, 1)).reshape(32) % P
        assert all(int(li @ (C.dot(G[a]) % P) @ li % P) == 0 for a in range(11)) or True
        quad = [int((li.astype(object) @ (C.dot(G[a])).astype(object) @ li.astype(object)) % P) for a in range(11)]
        assert all(x == 0 for x in quad), 'S lambda not pure'
        X = F.superfield(terms, li)
        for j in reversed(T):
            X = F.apply_q(X, E32[H.FI[j]], K0m)
        c, ls, M, ok = gauss_form(g, X)
        assert ok
        E = S[ODD, :]
        rows = [list(matmul(np.array(l, dtype=np.int64).reshape(1, 16), E).reshape(32)) for l in ls]
        Mt = matmul(matmul(E.T, np.array(M, dtype=np.int64)), E)
        # Gaussian Q-closure criterion: Q_i (c (l.theta)^r e^Q) = 0  <=>  [r=1] lam.l = 0 and lam^T (M - K_i/2) in span(l);
        #                                                               [r=0] lam^T (M - K_i/2) = 0
        Ki = Kof(ks[len(ext)])
        row = (lam.astype(object).dot(((Mt - inv(2) * Ki) % P).astype(object)) % P).astype(np.int64)
        if len(ls) == 0:
            crit = not np.any(row % P)
        else:
            lr = np.array(rows[0], dtype=np.int64) % P
            dotl = int(lam.astype(object).dot(lr.astype(object)) % P)
            crit = dotl == 0 and nmod_mat([list(map(int, row)), list(map(int, lr))], P).rank() <= 1
        ext.append(dict(c=c, rows=rows, M=Mt, r=len(ls), Q_criterion=bool(crit)))
        print('external', T, 'r =', len(ls), 'Gaussian Q-criterion', ext[-1]['Q_criterion'], round(time.time() - t0, 1), flush=True)
    Ks = [Kof(k) for k in ks]
    Mtot = sum(e['M'] for e in ext) % P
    ctot = 1
    for e in ext:
        ctot = ctot * e['c'] % P
    allrows = [r for e in ext for r in e['rows']]
    inv2 = inv(2)

    def integral(prefix_rows, rows_list, coeff):
        return coeff * berezin_pf(prefix_rows + rows_list, Mtot.tolist(), 32) % P

    # (1) plain five-point theta integrals with random even insertions (degree 0, 2, 4)
    plain = []
    for deg in (0, 2, 4):
        ins = [list(rng.integers(0, P, 32)) for _ in range(deg)]
        ts = time.time()
        val = integral(ins, allrows, ctot)
        plain.append(dict(insertion_degree=deg, value=val, bordered_size=32 + deg + len(allrows),
                          seconds=round(time.time() - ts, 3)))
        print(plain[-1], flush=True)
    # (1b) BRST Ward identity: sum_i Q_i acts on the product as lambda.d (sum K_i = 0), and lambda.d is acyclic on
    #      Lambda(C^32) (contraction with lambda != 0), so int d^32 theta Psi_1...Psi_5 = 0 exactly; control: perturb M_1
    pert = ext[0]['M'].copy()
    a_, b_ = 3, 17
    pert[a_, b_] = (pert[a_, b_] + 1) % P; pert[b_, a_] = (pert[b_, a_] - 1) % P
    Mpert = (Mtot - ext[0]['M'] + pert) % P
    brst = dict(value=plain[0]['value'],
                control_perturbed=ctot * berezin_pf(allrows, Mpert.tolist(), 32) % P)
    print('BRST Ward', brst, flush=True)
    # (2) Ward identity
    ward = []
    for trial in range(6):
        a = int(rng.integers(0, 32))
        u = list(rng.integers(0, P, 32)); u[a] = 0
        total, terms_ = 0, []
        par = 0
        for i, e in enumerate(ext):
            Nrow = list(((e['M'] + inv2 * Ks[i]) % P)[a])       # ((M + K/2) theta)_a  as a row
            sgn = -1 if par % 2 else 1
            pre = [r for j in range(i) for r in ext[j]['rows']]
            post = [r for j in range(i + 1, 5) for r in ext[j]['rows']]
            if e['r'] == 1:
                l = e['rows'][0]
                t1 = integral([u], pre + post, ctot * l[a] % P)                       # c l_a e^Q
                t2 = integral([u], pre + [l, Nrow] + post, (-ctot) % P)               # - c (l.theta)(N theta)_a e^Q
                term = (t1 + t2) % P
            else:
                term = integral([u], pre + [Nrow] + post, ctot)
            terms_.append(int(term))
            total = (total + sgn * term) % P
            par += e['r']
        ward.append(dict(a=a, terms=terms_, sum=int(total), nontrivial=sum(1 for x in terms_ if x) >= 2))
        print(ward[-1], flush=True)
    json.dump(dict(prime=P, momenta=[list(map(int, k)) for k in ks], labels=[list(T) for T in labels],
                   brst_ward=brst, r=[e['r'] for e in ext], gaussian_Q_criterion=[e['Q_criterion'] for e in ext], plain=plain, ward=ward,
                   ward_all_zero=all(w['sum'] == 0 for w in ward), ward_nontrivial=all(w['nontrivial'] for w in ward)),
              open('C0006-five%s.json' % H.SUF, 'w'), indent=1)
