"""Euclidean 11D Clifford algebra, 32x32, exact Gaussian-integer entries (numpy complex128, integer valued)."""
import numpy as np
s0 = np.eye(2, dtype=complex); s1 = np.array([[0, 1], [1, 0]], dtype=complex)
s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.array([[1, 0], [0, -1]], dtype=complex)
def kron(*ms):
    out = np.array([[1]], dtype=complex)
    for m in ms: out = np.kron(out, m)
    return out
def gammas():
    G = []
    for k in range(5):
        pre = [s3]*k; post = [s0]*(4-k)
        G.append(kron(*pre, s1, *post)); G.append(kron(*pre, s2, *post))
    g11 = np.eye(32, dtype=complex)
    for g in G: g11 = g11 @ g
    # make it square to +1 and anticommute
    c = (g11 @ g11)[0, 0]
    g11 = g11 * (1j if abs(c + 1) < 1e-9 else 1)
    G.append(g11)
    return G
G = gammas()
D = 11
for a in range(D):
    for b in range(D):
        ac = G[a] @ G[b] + G[b] @ G[a]
        assert np.allclose(ac, 2*(a == b)*np.eye(32)), (a, b)
assert all(np.allclose(g, np.round(g.real) + 1j*np.round(g.imag)) for g in G)
if __name__ == '__main__':
    print('11D Euclidean Clifford OK; trace of product of all 11 =', np.trace(np.linalg.multi_dot(G)))
