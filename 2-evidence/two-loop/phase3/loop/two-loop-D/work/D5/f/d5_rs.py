"""Track D, INSTR-D-0005 (D5.1): RS kinetic operator, propagator numerator S9 and RS-graviton vertex (32 V), copied verbatim from
work/D2/grav_rs_loop.py (INSTR-D-0002) up to the propagator check and vertex(); nothing else changed."""
import numpy as np, sympy as sp, itertools, hashlib, json, sys
from cliff11 import G as Gc, D as DIM
PRIMES = [1048573, 1048549, 1048517, 1048433]  # p = 1 mod 4 (checked below)
for p in PRIMES: assert sp.isprime(p) and p % 4 == 1
XI_NUM, XI_DEN = -9, 4
SCALE_V = 32            # V is multiplied by 32 to clear denominators (xi/2*1/4*1/2)
def to_int(M):
    R = np.round(M.real).astype(np.int64); I = np.round(M.imag).astype(np.int64)
    assert np.allclose(M, R + 1j*I)
    return R, I
Gi = [to_int(g) for g in Gc]
def cmat(entries):  # helper: complex numpy from (R,I)
    return entries[0] + 1j*entries[1]
GC = [cmat(g) for g in Gi]
def g3(m, n, r):
    tot = np.zeros((32, 32), dtype=complex)
    for (a, b, c), sgn in (((m, n, r), 1), ((n, r, m), 1), ((r, m, n), 1), ((n, m, r), -1), ((m, r, n), -1), ((r, n, m), -1)):
        tot += sgn*GC[a] @ GC[b] @ GC[c]
    return tot/6
G3 = {(m, n, r): g3(m, n, r) for m in range(DIM) for n in range(DIM) for r in range(DIM)}
def slash(v): return sum(v[a]*GC[a] for a in range(DIM) if v[a] != 0) if any(v) else np.zeros((32, 32), complex)
def big(f):
    M = np.zeros((32*DIM, 32*DIM), dtype=complex)
    for a in range(DIM):
        for b in range(DIM):
            blk = f(a, b)
            if blk is not None: M[32*a:32*a+32, 32*b:32*b+32] = blk
    return M
def S9(p):
    ps = slash(p)
    return big(lambda r, s: GC[r] @ ps @ GC[s] + 9*ps*(r == s) - 2*(p[r]*GC[s] + GC[r]*p[s]))
def Kop(p, xi=XI_NUM/XI_DEN):
    ps = slash(p)
    return big(lambda mu, rho: sum(G3[(mu, nu, rho)]*p[nu] for nu in range(DIM)) + xi*GC[mu] @ ps @ GC[rho])
# propagator check (exact integers in float)
rng = np.random.default_rng(7)
pt = rng.integers(-3, 4, DIM); assert np.allclose(Kop(pt) @ S9(pt), 9*(pt @ pt)*np.eye(32*DIM)), 'propagator'
def vertex(q, k, H):
    """32*V for incoming psi momentum q, graviton momentum k, polarization H (symmetric 11x11)."""
    xi = XI_NUM/XI_DEN
    trH = np.trace(H)
    qs = slash(q); ks = slash(k)
    Hq = H @ q                               # (H q)_b = sum_nu H_{nu b} q_nu
    HG = [sum((H[m, a]*GC[a] for a in range(DIM) if H[m, a] != 0), np.zeros((32, 32), complex)) for m in range(DIM)]   # sum_a H_{m a} Gamma^a
    w = 0.5*(np.einsum('b,na->nab', k, H) - np.einsum('a,nb->nab', k, H))               # w[nu,a,b]
    Wsl = [0.25*sum(w[n, a, b]*GC[a] @ GC[b] for a in range(DIM) for b in range(DIM) if w[n, a, b] != 0) if np.any(w[n]) else np.zeros((32, 32), complex) for n in range(DIM)]
    HqG = slash(Hq)
    def blk(mu, rho):
        out = np.zeros((32, 32), complex)
        Gq = sum(G3[(mu, nu, rho)]*q[nu] for nu in range(DIM))
        out += 0.5*trH*Gq                                                                   # (a)
        out += -0.5*sum((H[mu, a]*sum(G3[(a, nu, rho)]*q[nu] for nu in range(DIM)) for a in range(DIM) if H[mu, a] != 0), np.zeros((32, 32), complex))   # (b1)
        out += -0.5*sum((G3[(mu, b, rho)]*Hq[b] for b in range(DIM) if Hq[b] != 0), np.zeros((32, 32), complex))           # (b2)
        out += -0.5*sum((H[rho, c]*sum(G3[(mu, nu, c)]*q[nu] for nu in range(DIM)) for c in range(DIM) if H[rho, c] != 0), np.zeros((32, 32), complex))  # (b3)
        out += sum(G3[(mu, nu, rho)] @ Wsl[nu] for nu in range(DIM))                        # (c)
        gf = 0.5*trH*GC[mu] @ qs @ GC[rho]                                                  # (d)
        gf += -0.5*HG[mu] @ qs @ GC[rho]                                                    # (e)
        gf += -0.5*GC[mu] @ HqG @ GC[rho]                                                   # (f)
        gf += -0.5*GC[mu] @ (qs + ks) @ HG[rho]                                             # (g)
        gf += GC[mu] @ sum(GC[nu] @ Wsl[nu] for nu in range(DIM)) @ GC[rho]                  # (h)
        out += xi*gf
        return out*SCALE_V
    return big(blk)
