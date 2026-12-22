"""
Track D, INSTR-D-0004 (D4.1). Exact Feynman rules (integer, i-stripped) for the O(g^2) Pauli sector of the
local-SUSY Faddeev-Popov ghosts of the Gamma.psi-gauge CJS action coupled to the three-form, in a background
graviton (symmetric vielbein e = 1 + H/2), Euclidean, all algebra strictly 11-dimensional (32x32 Clifford).
  ghost:   cbar e Gamma^a e_a^mu (d_mu + 1/4 w_mu bc Gamma^bc) c            -> s(q) = qslash (/q^2), vertex V'(q,k,H)
  Pauli:   g cbar e Gamma^{abcd} e_a^nu ... G_{nu rho sigma lam} c           -> Gamma^A G_A (A = ordered 4-form index)
  3-form:  (1/2) sqrt(g) <G,G>_g + background-covariant Lorenz gauge fixing  -> enters only via <GG>
           <GG>_0(p) = P(p) P(p)^T / p^2,  P(p) = (p wedge .): 3-forms -> 4-forms,
           insertion: -<GG>_0 V <GG>_0,  V = (1/2) trH - Hder  (Hder = derivation of H on 4-forms);
           gauge-fixing variations drop out because <G (d.C)>_0 = 0; the 3-form ghost tower decouples.
Clifford image of p wedge e_c (c = ordered 3-form) is M_c(p) = sum_A P_{Ac}(p) Gamma^A = (1/2)[pslash, Gamma^c].
Scalings (integers): ghost vertex x8, Pauli-H vertex x2, C-line insertion kernel x2 (undone in the assembly).
"""
import numpy as np, itertools
from cliff11 import G as Gc, D as DIM
def to_int(M):
    R = np.round(M.real).astype(np.int64); I = np.round(M.imag).astype(np.int64)
    assert np.allclose(M, R + 1j*I); return R, I
GC = [Gc[a] for a in range(DIM)]
def gprod(idx):
    M = np.eye(32, dtype=complex)
    for i in idx: M = M @ GC[i]
    return M
F3 = list(itertools.combinations(range(DIM), 3)); F4 = list(itertools.combinations(range(DIM), 4))
I3 = {c: i for i, c in enumerate(F3)}; I4 = {A: i for i, A in enumerate(F4)}
G4 = np.array([gprod(A) for A in F4])            # Gamma^A, A ordered (distinct indices: antisymmetrized = product)
G3 = np.array([gprod(c) for c in F3])
def sort_sign(t):
    t = list(t); s = 1
    for i in range(len(t)):
        for j in range(len(t) - 1 - i):
            if t[j] > t[j+1]: t[j], t[j+1] = t[j+1], t[j]; s = -s
    return tuple(t), s
# P(p) = sum_nu p_nu Pnu[nu],  (p wedge C)_{abcd} = p_a C_bcd - p_b C_acd + p_c C_abd - p_d C_abc
Pnu = np.zeros((DIM, len(F4), len(F3)), dtype=np.int64)
for Ai, A in enumerate(F4):
    for pos in range(4):
        rest = tuple(x for j, x in enumerate(A) if j != pos)
        Pnu[A[pos], Ai, I3[rest]] += (-1)**pos
# Lambda^nu_c = sum_A Pnu[nu]_{A c} Gamma^A  (so M_c(p) = sum_nu p_nu Lambda^nu_c)
Lam = np.einsum('nAc,Aij->ncij', Pnu.astype(complex), G4)
def Hder4(H):
    """derivation of the symmetric matrix H on 4-forms: (Hw)_{a1..a4} = sum_slots sum_b H_{a_i b} w_{.. b ..}"""
    M = np.zeros((len(F4), len(F4)), dtype=np.int64)
    for Ai, A in enumerate(F4):
        for pos in range(4):
            for b in range(DIM):
                if H[A[pos], b] == 0: continue
                t = list(A); t[pos] = b
                if len(set(t)) < 4: continue
                st, s = sort_sign(t)
                M[Ai, I4[st]] += s*H[A[pos], b]
    return M
def slash_stack():
    return np.array(GC)                               # (11,32,32)
def ghost_vertex8(q, k, H, wsign=1):
    """8 x [ (1/2)trH qslash - (1/2)(Hq)slash + Gamma^nu (1/4) w_nu ab Gamma^a Gamma^b ],  w_nu ab = (1/2)(k_b H_nu a - k_a H_nu b)"""
    out = 4*np.trace(H)*sum(q[a]*GC[a] for a in range(DIM)) - 4*sum((H @ q)[a]*GC[a] for a in range(DIM))
    for nu in range(DIM):
        for a in range(DIM):
            for b in range(DIM):
                w = (k[b]*H[nu, a] - k[a]*H[nu, b])           # = 2 w_nu ab
                if w: out = out + wsign*w*(GC[nu] @ GC[a] @ GC[b])   # 8 * (1/4) * (w/2) = w
    return out
if __name__ == '__main__':
    # pointwise check: ghost vertex = K(q+k) T - Tbar K(q) with K(p) = pslash (i-stripped), fitted universal coefficients
    rng = np.random.default_rng(1)
    def sl(v): return sum(v[a]*GC[a] for a in range(DIM))
    def basis(q, kk, z):
        lam = sum((kk[a]*z[b] - kk[b]*z[a])*(GC[a] @ GC[b]) for a in range(DIM) for b in range(DIM) if a != b)
        return [(z @ q)*np.eye(32), (z @ kk)*np.eye(32), lam]
    rows, rhs = [], []
    for s in range(3):
        q = rng.integers(-3, 4, DIM); kk = rng.integers(-2, 3, DIM); z = rng.integers(-2, 3, DIM)
        V = ghost_vertex8(q, kk, np.outer(kk, z) + np.outer(z, kk))
        cols = [sl(q + kk) @ b for b in basis(q, kk, z)] + [b @ sl(q) for b in basis(q, kk, z)]
        rows.append(np.array([c.reshape(-1) for c in cols]).T); rhs.append(V.reshape(-1))
    A = np.vstack(rows); b = np.concatenate(rhs)
    sol = np.linalg.lstsq(A, b, rcond=None)[0]
    print('ghost vertex identity coefficients (T: zq, zk, lamG | Tbar: zq, zk, lamG):', np.round(sol.real, 6), 'residual %.1e' % np.abs(A @ sol - b).max())
    # sanity: Clifford image identity M_c(p) = (1/2)[pslash, Gamma^c]
    p = rng.integers(-3, 4, DIM); ps = sl(p)
    Mc = np.einsum('n,ncij->cij', p.astype(complex), Lam)
    comm = 0.5*(np.einsum('ij,cjk->cik', ps, G3) - np.einsum('cij,jk->cik', G3, ps))
    print('M_c = (1/2)[pslash, Gamma^c]:', np.allclose(Mc, comm))
