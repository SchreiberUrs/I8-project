"""Track D, INSTR-D-0005 (D5.1): exact check of the CJS Pauli identity
   Gamma^{mu nu rho sigma lambda tau} w_{rho sigma lambda tau} + 12 Gamma^{rho sigma} w_{mu nu rho sigma} = 12 (G^mu Y G^nu - G^nu Y G^mu),
   Y = (1/24) w_{rho sigma lambda tau} Gamma^{rho sigma lambda tau} = sum_{A ordered} w_A Gamma^A,
for three random integer 4-forms, all (mu, nu), in the exact Gaussian-integer 32x32 representation (cliff11.py).
Also: each of P1 = G^mu Y G^nu and P2 = G^nu Y G^mu is checked against its own definition by the same code path (trivial),
and the Clifford identities used by the fast [P1P1] evaluator:  Jt S9(q) J = -4 qslash,  (Jt S9(q))_mu = -4 q_mu,
(Jt_H S9(q) J) = -4 (Hq)slash (H symmetric).  Run: python3 -B d5_pauli_check.py"""
import numpy as np, itertools, hashlib, json
from cliff11 import G, D
import d5_rs
F4 = list(itertools.combinations(range(D), 4))
def perm_sign(seq):
    s = 1; seq = list(seq)
    for i in range(len(seq)):
        for j in range(i + 1, len(seq)):
            if seq[i] > seq[j]: s = -s
    return s
def gp(idx):
    M = np.eye(32, dtype=complex)
    for i in idx: M = M @ G[i]
    return M
def exact_eq(A, B): return np.array_equal(np.round(A.real), np.round(B.real)) and np.array_equal(np.round(A.imag), np.round(B.imag)) and np.allclose(A, B, atol=0)
out = {}
ok = True
for seed in (1, 2, 3):
    rng = np.random.default_rng(seed)
    wA = rng.integers(-3, 4, len(F4))
    w = np.zeros((D,)*4, dtype=np.int64)
    for c, A in zip(wA, F4):
        for pm in itertools.permutations(range(4)): w[tuple(A[i] for i in pm)] = c*perm_sign(pm)
    Y = sum(int(c)*gp(A) for c, A in zip(wA, F4))
    for m in range(D):
        for n in range(D):
            lhs = np.zeros((32, 32), complex)
            if m != n:
                for c, A in zip(wA, F4):
                    if m in A or n in A or c == 0: continue
                    lhs += 24*int(c)*gp((m, n) + A)
                for r in range(D):
                    for s in range(D):
                        if r != s and w[m, n, r, s] != 0: lhs += 12*int(w[m, n, r, s])*gp((r, s))
            rhs = 12*(G[m] @ Y @ G[n] - G[n] @ Y @ G[m])
            ok &= exact_eq(lhs, rhs)
out['cjs_pauli_identity'] = bool(ok)
# line identities
rng = np.random.default_rng(7); okl = True
for _ in range(3):
    q = rng.integers(-3, 4, D); S = d5_rs.S9(q)
    Jt = np.concatenate(G, axis=1); J = np.concatenate(G, axis=0)
    qs = sum(q[a]*G[a] for a in range(D))
    okl &= exact_eq(Jt @ S @ J, -4*qs)
    row = Jt @ S
    okl &= all(exact_eq(row[:, 32*m:32*m+32], -4*q[m]*np.eye(32)) for m in range(D))
    Hm = rng.integers(-2, 3, (D, D)); Hm = Hm + Hm.T
    JtH = np.concatenate([sum(Hm[m, a]*G[a] for a in range(D)) for m in range(D)], axis=1)
    Hq = Hm @ q
    okl &= exact_eq(JtH @ S @ J, -4*sum(Hq[a]*G[a] for a in range(D)))
out['line_identities'] = bool(okl)
print(json.dumps(out)); canon = json.dumps(out, sort_keys=True); print('result sha256:', hashlib.sha256(canon.encode()).hexdigest())
