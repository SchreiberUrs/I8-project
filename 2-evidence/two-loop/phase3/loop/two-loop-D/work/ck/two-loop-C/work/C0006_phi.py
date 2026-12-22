"""C6.2(e) (track C): the explicit 11D q-vacuum class phi (block (-3,0,0,0,4)) and an exact check of the resulting
superfield on the full 32-dimensional superspace.

phi in Lambda(thetat'^0..7) (x) C[cone]_3, thetat'^j = K_{i_j,32-i_j} theta^{(32-i_j)}, is extracted as a null vector of
ev_4 o d_3 that is not in the ideal (C0006_vacclass).  The superfield
    Psi_0(theta, lambda) = prod_j (1 - 1/2 theta^{(i_j)} thetat'^j) . phi(thetat', lambda)        (q-vacuum)
depends only on the 16 odd theta-coordinates (theta_k-independent, so q_u Psi_0 = 0 for u in ker K) and is checked to
satisfy  Q Psi_0 = lambda^a (d_a - 1/2 (K theta)_a) Psi_0 = 0  exactly at random points of the cone (Grassmann algebra
on the 16 odd generators, 2^16 components), and q_{e_j} Psi_0 = 0.  Its creation descendants c^S Psi_0, c_j = q_{f_j},
give the 256 states.  Reports the support of phi (thetat-degrees, lambda coordinates).
"""
import os as _os, sys
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import json, time, itertools
import numpy as np
from flint import nmod_mat
import C0006_halfsusy11 as H
from C0006_vacclass import rank_modp, cone_points, monval
import C0002_kernels as K0

P = H.P
WSTAR = (-3, 0, 0, 0, 4)


def nullspace_modp(A, extra=40, seed=7):
    """null space of A (m x n, m >> n) via a random row compression to n + extra rows, then flint rref."""
    m, n = A.shape
    rng = np.random.default_rng(seed)
    k = min(m, n + extra)
    R = rng.integers(0, P, (k, m))
    B = np.zeros((k, n), dtype=np.int64)
    step = 3000
    for s in range(0, m, step):
        B = (B + (R[:, s:s + step].astype(np.float64).dot(A[s:s + step].astype(np.float64)) % P).astype(np.int64)) % P
    M = nmod_mat(B.tolist(), P)
    Rr, rk = M.rref()
    piv = [next(j for j in range(n) if int(Rr[i, j])) for i in range(rk)]
    free = [j for j in range(n) if j not in piv]
    out = []
    for f in free:
        v = np.zeros(n, dtype=np.int64); v[f] = 1
        for i, pj in enumerate(piv):
            v[pj] = (-int(Rr[i, f])) % P
        out.append(v)
    return out, rk


def build(w, pts):
    w1 = H.add(w, H.DW)
    X3 = H.basis(3, w)
    rows4 = {}
    for S in H.SUBS:
        k = len(H.monos(4).get(H.sub(w1, H.SW[S]), []))
        if k:
            rows4[S] = k
    off, rowoff = 0, {}
    for S, k in rows4.items():
        rowoff[S] = off; off += k
    E4 = np.zeros((off, len(X3)), dtype=np.int64)
    for ci, (S, m) in enumerate(X3):
        for (S2, m2), c in H.d_apply(S, m).items():
            o = rowoff[S2]
            for p in range(rows4[S2]):
                E4[o + p, ci] = (E4[o + p, ci] + c * monval(m2, pts[p])) % P
    return X3, E4


def ev3(X3, v, pts):
    """evaluation of the element sum v_i X3_i on the cone, per thetat-subset: returns True if nonzero (not in ideal)."""
    byS = {}
    for (S, m), c in zip(X3, v):
        if c:
            byS.setdefault(S, []).append((m, int(c)))
    for S, terms in byS.items():
        for p in range(len(terms) + 3):
            val = sum(c * monval(m, pts[p]) for m, c in terms) % P
            if val:
                return True
    return False


# ---------------------------------------------------------------- Grassmann algebra on the 16 odd theta-coordinates
ODD = list(range(1, 32, 2))
OIDX = {c: i for i, c in enumerate(ODD)}
NG = 16
DIM = 1 << NG
POP = np.array([bin(i).count('1') for i in range(DIM)])


def g_mul_gen(F, i):
    """theta_i * F (generator i on the left): sign = (-1)^(# set bits below i)."""
    out = np.zeros(DIM, dtype=np.int64)
    masks = np.arange(DIM)
    sel = (masks >> i) & 1 == 0
    src = masks[sel]
    below = np.array([bin(x & ((1 << i) - 1)).count('1') for x in src])
    sg = np.where(below % 2 == 0, 1, -1)
    out[src | (1 << i)] = (sg * F[src]) % P
    return out


def g_der(F, i):
    """left derivative d/dtheta_i."""
    out = np.zeros(DIM, dtype=np.int64)
    masks = np.arange(DIM)
    sel = (masks >> i) & 1 == 1
    src = masks[sel]
    below = np.array([bin(x & ((1 << i) - 1)).count('1') for x in src])
    sg = np.where(below % 2 == 0, 1, -1)
    out[src ^ (1 << i)] = (sg * F[src]) % P
    return out


def superfield(phi_terms, lam):
    """Psi_0 at the point lam: prod_j (1 - 1/2 KAP_j theta^{e_j} theta^{f_j}) * phi(thetat'), thetat'^j = KAP_j theta^{f_j}."""
    G = np.zeros(DIM, dtype=np.int64)
    for (S, m), c in phi_terms:
        val = c * monval(m, lam) % P
        if not val:
            continue
        mono = np.zeros(DIM, dtype=np.int64); mono[0] = 1
        coef = val
        for j in reversed(S):                       # build thetat'^{S} = thetat'^{s1} ... thetat'^{sk} (left-multiply)
            mono = g_mul_gen(mono, OIDX[H.FI[j]])
            coef = coef * H.KAP[j] % P
        G = (G + coef * mono) % P
    inv2 = pow(2, P - 2, P)
    for j in range(H.NT):
        # (1 - 1/2 KAP theta^e theta^f) * G
        t = g_mul_gen(g_mul_gen(G, OIDX[H.FI[j]]), OIDX[H.EI[j]])
        G = (G - H.KAP[j] * inv2 % P * t) % P
    return G


def Kmat():
    G = [g.astype(np.int64) for g in K0.G]
    C = K0.C.astype(np.int64)
    return (C.dot(G[0]) + C.dot(G[5])) % P


def apply_Q(F, lam, Km):
    """Q F = lambda^a (d_a - 1/2 (K theta)_a) F on functions of the odd theta's (d along even coords vanishes)."""
    out = np.zeros(DIM, dtype=np.int64)
    inv2 = pow(2, P - 2, P)
    for c in ODD:
        if lam[c] % P:
            out = (out + int(lam[c]) * g_der(F, OIDX[c])) % P
    # - 1/2 (lambda^T K theta) F
    lK = lam.dot(Km) % P
    for c in ODD:
        if lK[c] % P:
            out = (out - inv2 * int(lK[c]) % P * g_mul_gen(F, OIDX[c])) % P
    for c in range(0, 32, 2):
        assert lK[c] % P == 0
    return out


def apply_q(F, v, Km):
    """q_v F = v^a (d_a + 1/2 (K theta)_a) F."""
    out = np.zeros(DIM, dtype=np.int64)
    inv2 = pow(2, P - 2, P)
    for c in ODD:
        if v[c] % P:
            out = (out + int(v[c]) * g_der(F, OIDX[c])) % P
    vK = v.dot(Km) % P
    for c in ODD:
        if vK[c] % P:
            out = (out + inv2 * int(vK[c]) % P * g_mul_gen(F, OIDX[c])) % P
    return out


if __name__ == '__main__':
    t0 = time.time()
    maxpts = max(len(v) for v in H.monos(4).values())
    pts = cone_points(maxpts, 2026112006)
    X3, E4 = build(WSTAR, pts)
    print('built', E4.shape, round(time.time() - t0, 1), flush=True)
    ns, rk = nullspace_modp(E4)
    print('null space dim', len(ns), 'rank', rk, round(time.time() - t0, 1), flush=True)
    # separate the ideal part (ev3 = 0) from the class
    ideal_part, cls = [], []
    for v in ns:
        (cls if ev3(X3, v, pts) else ideal_part).append(v)
    # reduce: build a basis of the ideal-part span and pick the class vector reduced modulo it
    # (any class vector works; choose the one with the smallest support among simple combinations)
    phi = min(cls, key=lambda v: int(np.count_nonzero(v)))
    terms = [(X3[i], int(phi[i])) for i in range(len(X3)) if phi[i]]
    sup_deg = {}
    coords = set()
    for (S, m), c in terms:
        sup_deg[len(S)] = sup_deg.get(len(S), 0) + 1
        coords.update(m)
    info = dict(block=list(WSTAR), null_dim=len(ns), class_vectors=len(cls), ideal_vectors=len(ideal_part),
                phi_terms=len(terms), thetat_degree_histogram=sup_deg,
                lambda_coordinates_used=sorted(coords), only_even_coordinates=all(c % 2 == 0 for c in coords))
    print(info, flush=True)
    # ---- exact check on the full superspace at fresh cone points
    Km = Kmat()
    chk = []
    fresh = cone_points(4, 777)
    for lam in fresh:
        F = superfield(terms, lam)
        QF = apply_Q(F, lam, Km)
        qe = [int(np.count_nonzero(apply_q(F, np.eye(32, dtype=np.int64)[H.EI[j]], Km))) for j in range(H.NT)]
        chk.append(dict(F_nonzero=int(np.count_nonzero(F)), QF_nonzero=int(np.count_nonzero(QF)),
                        q_e_nonzero=qe, theta_degrees=sorted(set(int(POP[i]) for i in np.nonzero(F)[0]))))
        print(chk[-1], round(time.time() - t0, 1), flush=True)
    out = dict(prime=P, info=info, full_superspace_checks=chk, phi=[[list(S), list(m), c] for (S, m), c in terms])
    json.dump(out, open('C0006-phi%s.json' % H.SUF, 'w'), indent=1)
