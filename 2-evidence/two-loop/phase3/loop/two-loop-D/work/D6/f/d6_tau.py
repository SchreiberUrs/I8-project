"""
Track D, INSTR-D-0006: Clifford-basis ("tau-space") engine for the C-line kernel.
Basis E_A = Gamma^{a1}...Gamma^{ak}, A subset of {0..10}, |A| <= 5 (1024 elements; Pauli-type monomial matrices).
For a 32x32 matrix M: tau_A(M) = tr(E_A M)  (exact; one 1024x1024 transform).
  * tau(M Gamma^mu)_A = phL[mu,A] tau(M)_{iL[mu,A]}   with  Gamma^mu E_A = phL E_{iL}
  * tau(Gamma^mu M)_A = phR[mu,A] tau(M)_{iR[mu,A]}   with  E_A Gamma^mu = phR E_{iR}
  * F4(E_A) = lam_A E_A (diagonal), E_A^2 = s_A, so  tr[F4(Z) W] = sum_A om_A tau_A(Z) tau_A(W),  om_A = lam_A/(32 s_A).
The D4 kernel  core = sum_{t,u} c_t c_u tr[F4(R_t S_B L_u) R_u S_A L_t]  is evaluated with term lists in factor form
(factors: ('g', a) = Gamma^a, ('p', q) = qslash, ('h', H) = (H Gamma)-type index sums are handled by callers), applying the
factors to tau-vectors as (weighted) signed permutations: about 1024 operations per factor-gamma instead of a 1024^2 matvec.
Run (self-test): python3 -B d6_tau.py
"""
import numpy as np, itertools, sympy as sp
from cliff11 import G as Gc, D as DIM
SUBS = [A for k in range(6) for A in itertools.combinations(range(DIM), k)]
def _gp(A):
    M = np.eye(32, dtype=complex)
    for a in A: M = M @ Gc[a]
    return M
E = np.array([_gp(A) for A in SUBS])                                    # (1024, 32, 32), Gaussian integers
TMAT = E.transpose(0, 2, 1).reshape(1024, 1024).T                         # tau = vec(M) @ TMAT  (row-major vec)
def _locate_all(Ms):
    """Ms (n, 32, 32) each proportional to a basis element -> (index, phase)"""
    t = Ms.reshape(len(Ms), 1024) @ TMAT                                   # tau_C(M) = tr(E_C M)
    idx = np.argmax(np.abs(t) > 0.5, axis=1)
    assert np.all((np.abs(t) > 0.5).sum(axis=1) == 1)
    C = idx; trEC2 = np.array([np.trace(E[c] @ E[c]) for c in C])
    return C, t[np.arange(len(C)), C]/trEC2
import os
F4L = list(itertools.combinations(range(DIM), 4))
_TAB = 'd6_tau_tables.npz'      # cache of the exact tables below (recomputed if absent; the self-test re-checks them)
if os.path.exists(_TAB):
    _z = np.load(_TAB); iL, phL, iR, phR, SA_, LAM = _z['iL'], _z['phL'], _z['iR'], _z['phR'], _z['SA_'], _z['LAM']
else:
    iL = np.zeros((DIM, 1024), dtype=np.int64); phL = np.zeros((DIM, 1024), dtype=complex)
    iR = np.zeros((DIM, 1024), dtype=np.int64); phR = np.zeros((DIM, 1024), dtype=complex)
    for mu in range(DIM):
        iL[mu], phL[mu] = _locate_all(np.einsum('ij,ajk->aik', Gc[mu], E))
        iR[mu], phR[mu] = _locate_all(np.einsum('aij,jk->aik', E, Gc[mu]))
    SA_ = np.array([(-1)**(len(A)*(len(A) - 1)//2) for A in SUBS])           # E_A^2
    LAM = np.array([sum((-1)**len(set(A) & set(B)) for B in F4L) for A in SUBS])   # Gamma^B E_A Gamma^B = (-1)^{|A cap B|} E_A
    np.savez(_TAB, iL=iL, phL=phL, iR=iR, phR=phR, SA_=SA_, LAM=LAM)
class Tau:
    def __init__(self, p):
        self.p = p; ip = int(sp.sqrt_mod(-1, p)); self.ip = ip
        mm = lambda Z: np.mod(np.round(Z.real).astype(np.int64) + ip*np.round(Z.imag).astype(np.int64), p)
        self.T = mm(TMAT).astype(np.float64)
        self.iL, self.iR = iL, iR
        self.phL = mm(phL).astype(np.float64); self.phR = mm(phR).astype(np.float64)
        self.om = np.array([LAM[a]*pow(32*int(SA_[a]) % p, -1, p) % p for a in range(1024)], dtype=np.float64)
    def tau(self, M):           # M (..., 32, 32) mod p -> (..., 1024)
        sh = M.shape[:-2]
        return np.mod(M.reshape(-1, 1024) @ self.T, self.p).reshape(sh + (1024,))
    def rg(self, t, mu):        # tau(M Gamma^mu)
        return np.mod(t[..., self.iL[mu]]*self.phL[mu], self.p)
    def lg(self, t, mu):        # tau(Gamma^mu M)
        return np.mod(t[..., self.iR[mu]]*self.phR[mu], self.p)
    def rp(self, t, q):         # tau(M qslash), q (B, 11) mod p, t (..., B, 1024)
        acc = 0
        for a in range(DIM): acc = acc + np.mod(self.rg(t, a)*q[:, a:a+1], self.p)
        return np.mod(acc, self.p)
    def lp(self, t, q):
        acc = 0
        for a in range(DIM): acc = acc + np.mod(self.lg(t, a)*q[:, a:a+1], self.p)
        return np.mod(acc, self.p)
    def apply_right(self, t, factors):     # tau(M f1 f2 ...)
        for kind, v in factors: t = self.rg(t, v) if kind == 'g' else self.rp(t, v)
        return t
    def apply_left(self, t, factors):      # tau(f1 f2 ... M): apply the last factor first
        for kind, v in reversed(factors): t = self.lg(t, v) if kind == 'g' else self.lp(t, v)
        return t
    def core(self, tSA, tSB, left, right):
        """sum_{t,u} c_t c_u tr[F4(R_t S_B L_u) R_u S_A L_t]; tSA, tSB: (B, 1024) tau-vectors;
        left/right: lists of (coef (B,), Lfactors, Rfactors); left = x-side terms (t), right = y-side terms (u)"""
        p = self.p; val = 0
        cache = {}
        for ct, Lt, Rt in left:
            X = self.apply_left(tSB, Rt)                       # tau(R_t S_B)
            for cu, Lu, Ru in right:
                key = ('Y', id(Ru), id(Lt))
                Z = self.apply_right(X, Lu)                    # tau(R_t S_B L_u)
                W = self.apply_right(self.apply_left(tSA, Ru), Lt)    # tau(R_u S_A L_t)
                s = np.mod(np.sum(np.mod(Z*self.om, p)*W, axis=-1), p) if False else np.mod(np.einsum('...a,...a->...', np.mod(Z*self.om, p), W), p)
                val = np.mod(val + np.mod(np.mod(ct*cu, p)*s, p), p)
        return val
if __name__ == '__main__':
    import json, hashlib
    out = {}
    out['lam_by_grade'] = {k: sorted(set(int(LAM[i]) for i, A in enumerate(SUBS) if len(A) == k)) for k in range(6)}
    # exact checks: F4(E_A) = lam_A E_A on all A; tau-pairing identity on random matrices; gamma perm tables
    sel = list(range(0, 1024, 7))                                         # every 7th basis element (147, all grades)
    GB = np.array([_gp(B) for B in F4L])
    F4m = np.einsum('bij,ajk,bkl->ail', GB, E[sel], GB, optimize=True)
    out['F4_diagonal_on_147_elements'] = bool(np.allclose(F4m, LAM[sel][:, None, None]*E[sel]))
    rng = np.random.default_rng(1)
    Z = rng.integers(-3, 4, (32, 32)) + 1j*rng.integers(-3, 4, (32, 32)); W = rng.integers(-3, 4, (32, 32)) + 1j*rng.integers(-3, 4, (32, 32))
    tZ = Z.reshape(1024) @ TMAT; tW = W.reshape(1024) @ TMAT
    F4Z = np.einsum('bij,jk,bkl->il', GB, Z, GB, optimize=True)
    out['pairing'] = bool(np.isclose(np.trace(F4Z @ W), np.sum(LAM/(32*SA_)*tZ*tW)))
    ok = True
    for mu in range(DIM):
        ok &= np.allclose((Z @ Gc[mu]).reshape(1024) @ TMAT, phL[mu]*tZ[iL[mu]])
        ok &= np.allclose((Gc[mu] @ Z).reshape(1024) @ TMAT, phR[mu]*tZ[iR[mu]])
    out['gamma_perms'] = bool(ok)
    print(json.dumps(out)); print('result sha256:', hashlib.sha256(json.dumps(out, sort_keys=True).encode()).hexdigest())
# ---------------------------------------------------------------- compiled kernels (d6_tauc.c via ctypes)
import ctypes, os as _os
def _code(ph):
    c = np.zeros(ph.shape, dtype=np.int64)
    c[np.isclose(ph, -1)] = 1; c[np.isclose(ph, 1j)] = 2; c[np.isclose(ph, -1j)] = 3
    assert np.all(np.isclose(ph, 1) | np.isclose(ph, -1) | np.isclose(ph, 1j) | np.isclose(ph, -1j))
    return c
_LIB = None
def _lib():
    global _LIB
    if _LIB is None:
        so = _os.path.join(_os.path.dirname(_os.path.abspath(__file__)) if '__file__' in globals() else '.', 'd6_tauc.so')
        if not _os.path.exists(so): _os.system('gcc -O3 -shared -fPIC -o "%s" "%s"' % (so, so[:-3] + '.c'))   # portable build (no -march)
        _LIB = ctypes.CDLL(so)
    return _LIB
_P = ctypes.POINTER(ctypes.c_int64)
def _ptr(a): return a.ctypes.data_as(_P)
class TauC(Tau):
    """Tau with int64 tau-vectors and compiled gamma / slash / weighted-dot kernels"""
    def __init__(self, p):
        super().__init__(p)
        self.lib = _lib()
        self.cL = _code(phL); self.cR = _code(phR)
        self.iLc = np.ascontiguousarray(iL, dtype=np.int64); self.iRc = np.ascontiguousarray(iR, dtype=np.int64)
        self.omi = self.om.astype(np.int64)
    def tau(self, M):
        return Tau.tau(self, M).astype(np.int64)
    def _g(self, t, mu, idx, code):
        t = np.ascontiguousarray(t, dtype=np.int64); out = np.empty_like(t)
        self.lib.gam1(_ptr(t), _ptr(out), ctypes.c_int64(t.size//1024), _ptr(np.ascontiguousarray(idx[mu])), _ptr(np.ascontiguousarray(code[mu])), ctypes.c_int64(self.p), ctypes.c_int64(self.ip))
        return out
    def rg(self, t, mu): return self._g(t, mu, self.iLc, self.cL)
    def lg(self, t, mu): return self._g(t, mu, self.iRc, self.cR)
    def _s(self, t, q, idx, code):
        t = np.ascontiguousarray(t, dtype=np.int64); out = np.empty_like(t)
        w = np.ascontiguousarray(np.mod(q, self.p), dtype=np.int64); B = w.shape[0]
        self.lib.slash(_ptr(t), _ptr(out), ctypes.c_int64(t.size//1024), ctypes.c_int64(B), _ptr(w), _ptr(idx), _ptr(code), ctypes.c_int64(self.p), ctypes.c_int64(self.ip))
        return out
    def rp(self, t, q): return self._s(t, q, self.iLc, self.cL)
    def lp(self, t, q): return self._s(t, q, self.iRc, self.cR)
    def core(self, tSA, tSB, left, right):
        p = self.p; val = 0
        tSA = np.ascontiguousarray(np.mod(tSA, p), dtype=np.int64); tSB = np.ascontiguousarray(np.mod(tSB, p), dtype=np.int64)
        ARu = [self.apply_left(tSA, Ru) for cu, Lu, Ru in right]
        for ct, Lt, Rt in left:
            X = self.apply_left(tSB, Rt)
            for (cu, Lu, Ru), AR in zip(right, ARu):
                Z = np.ascontiguousarray(self.apply_right(X, Lu), dtype=np.int64); W = np.ascontiguousarray(self.apply_right(AR, Lt), dtype=np.int64)
                s = np.empty(Z.size//1024, dtype=np.int64)
                self.lib.wdot(_ptr(Z), _ptr(W), ctypes.c_int64(Z.size//1024), _ptr(self.omi), ctypes.c_int64(p), _ptr(s))
                s = s.reshape(Z.shape[:-1])
                val = np.mod(val + np.mod(np.mod(ct*cu, p)*s, p), p)
        return val
