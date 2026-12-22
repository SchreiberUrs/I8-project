"""Track D, INSTR-D-0006: exact check of the P2 normal-ordering identity (Euclidean 11D Clifford, cliff11; Y of grade k):
   Gamma^nu Y Gamma^mu = - Gamma^mu Y Gamma^nu - 2 (-1)^k [ Gamma^mu (e^nu _| Y) + (-1)^(k-1) (e^mu _| Y) Gamma^nu
                                                           + 2 e^nu _| (e^mu _| Y) - delta^{mu nu} Y ],
   e^mu _| Z = (Gamma^mu Z - (-1)^j Z Gamma^mu)/2 for Z of grade j (interior product).
Every term on the right is uncrossed: each vector index sits on a gamma adjacent to its own spinor, on the form (C line),
or is contracted with the other end of the vertex (delta).  Checked for all mu, nu and k = 0..5 with random integer
forms (exact integer arithmetic).  Run: python3 -B d6_p2_normal.py"""
import numpy as np, itertools
from cliff11 import G, D
G = [np.round(g.real).astype(np.int64) + 1j*np.round(g.imag).astype(np.int64) for g in G]
rng = np.random.default_rng(5)
def form(k):
    Y = np.zeros((32, 32), complex)
    for A in itertools.combinations(range(D), k):
        c = int(rng.integers(-3, 4))
        if c:
            M = np.eye(32, dtype=complex)
            for a in A: M = M @ G[a]
            Y += c*M
    return Y
def intr(mu, Z, j): return (G[mu] @ Z - (-1)**j * Z @ G[mu])/2
ok = True
for k in range(6):
    Y = form(k); worst = 0
    for mu in range(D):
        for nu in range(D):
            lhs = G[nu] @ Y @ G[mu]
            rhs = -G[mu] @ Y @ G[nu] - 2*(-1)**k*(G[mu] @ intr(nu, Y, k) + (-1)**(k - 1)*intr(mu, Y, k) @ G[nu]
                                                 + 2*intr(nu, intr(mu, Y, k), k - 1) - (mu == nu)*Y)
            worst = max(worst, np.abs(lhs - rhs).max())
    print('grade', k, 'identity holds exactly:', worst == 0); ok &= (worst == 0)
print('ALL HOLD' if ok else 'FAIL')
