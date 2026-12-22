"""Minimal Grassmann algebra on 6 generators (numpy, dense 64-vectors) and the quadric-cone toy.

Toy: V = {q = 0} in C^4, q(u) = u0 u3 - u1 u2, B = polarisation (q(u) = B(u,u)).
'bar' spinors are kept as vectors chi = J conj(f), so that (lam fbar) = 2 B(lam, chi) = sum lam^k conj(f^k).
Generators: xi_0..xi_2 = components of g in a basis of T_f, xi_3..xi_5 = components of gbar in a basis of T_chi.
"""
import numpy as np
NG = 6; DIM = 1 << NG
def _sign(a, b):
    s = 0
    for i in range(NG):
        if (b >> i) & 1:
            s += bin(a >> (i + 1)).count("1")
    return -1.0 if s & 1 else 1.0
_PA, _PB, _PC, _PS = [], [], [], []
for A in range(DIM):
    for Bm in range(DIM):
        if A & Bm == 0:
            _PA.append(A); _PB.append(Bm); _PC.append(A | Bm); _PS.append(_sign(A, Bm))
_PA = np.array(_PA); _PB = np.array(_PB); _PC = np.array(_PC); _PS = np.array(_PS)
def gmul(x, y):
    out = np.zeros(DIM, dtype=complex)
    np.add.at(out, _PC, _PS * x[_PA] * y[_PB])
    return out
def gen(i):
    x = np.zeros(DIM, dtype=complex); x[1 << i] = 1.0; return x
def const(c):
    x = np.zeros(DIM, dtype=complex); x[0] = c; return x
def ginv(x):
    b = x[0]; n = x.copy(); n[0] = 0.0; n = -n / b
    acc = const(1.0); term = const(1.0)
    for _ in range(NG):
        term = gmul(term, n); acc = acc + term
    return acc / b
def gexp(x):
    b = x[0]; n = x.copy(); n[0] = 0.0
    acc = const(1.0); term = const(1.0)
    for k in range(1, NG + 1):
        term = gmul(term, n) / k; acc = acc + term
    return acc * np.exp(b)
def top(x): return x[DIM - 1]

Bm = 0.5 * np.array([[0, 0, 0, 1], [0, 0, -1, 0], [0, -1, 0, 0], [1, 0, 0, 0]], dtype=complex)
def q(u): return u[0] * u[3] - u[1] * u[2]
def B(u, v): return u @ Bm @ v
def seg(a, b): return np.array([a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1]])
def J(fb): return np.array([fb[3], -fb[2], -fb[1], fb[0]])
def conjv(f): return J(np.conj(f))

# Grassmann-valued vectors: arrays of shape (4, DIM)
def gB(U, Vv):
    out = np.zeros(DIM, dtype=complex)
    for i in range(4):
        for j in range(4):
            if Bm[i, j] != 0:
                out = out + Bm[i, j] * gmul(U[i], Vv[j])
    return out
def lift(v): return np.stack([const(c) for c in v])
def smul(s, Vv): return np.stack([gmul(s, Vv[i]) for i in range(4)])     # scalar on the left
def vmul(Vv, s): return np.stack([gmul(Vv[i], s) for i in range(4)])     # scalar on the right

def tangent_basis(f):
    row = (Bm @ f)[None, :]
    u, s, vh = np.linalg.svd(row)
    return vh[1:].conj().T            # 4x3, columns span {v : B(f,v)=0}

def setup(lam, f):
    chi = conjv(f)
    Tf = tangent_basis(f); Tc = tangent_basis(chi)
    g = np.zeros((4, DIM), dtype=complex); gb = np.zeros((4, DIM), dtype=complex)
    for k in range(3):
        g += np.outer(Tf[:, k], gen(k)); gb += np.outer(Tc[:, k], gen(3 + k))
    return chi, g, gb

def berezin_avg(X, e, t=2.0):
    """<X> with weight exp(-t e), e = B(gbar, g); X a Grassmann number."""
    w = gexp(-t * e)
    return top(gmul(w, X)) / top(w)
