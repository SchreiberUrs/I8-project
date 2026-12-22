"""C4.3a (track C): exact Cartan-normal pole orders of the verified CK operators (b0, b1, b2 of 1412.5983 (4.4a) as verified in
C0004_bghost; R^a as fixed in C0003_Roperator; T (4.4c); B = (lambda g_ab lambda)) on A's normal line
lambda(t) = e_0 + t e_7 with lbar = e_31 + e_24 (eta = 32 t exactly, C0002), random r in R_lbar and random k.
Each operator is represented by its coefficients in a lambda-independent basis (D_a D_b, D_a N-direction, d/dlambda^a, ...);
t^m * data(t) is a polynomial in t; it is interpolated exactly mod P from enough t-values and its order at t = 0 gives the pole.
"""
import os as _os, sys
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import itertools, json, time
import numpy as np
from C0004_bghost import *
import C0004_Tcheck as TC


class LinePoint(Point):
    def __init__(self, t, seed=11, nslots=3):
        rng = np.random.default_rng(seed)
        lam = (K.unit(0) + t * K.unit(7)) % P
        lb = K.unit(31) + K.unit(24)
        self.lam, self.lb = lam, lb
        rb = K.r_basis(lb)
        self.sl = [sum(int(rng.integers(-3, 4)) * v for v in rb) for _ in range(nslots)]
        self.k = rng.integers(-3, 4, 11) % P
        self.Mu = bil(lb, lb, 2); self.Ml = lowered(self.Mu, (0, 1))
        self.Pl = [lowered(bil(lb, s, 2), (0, 1)) for s in self.sl]
        self.Bl = {(i, j): lowered(bil(self.sl[i], self.sl[j], 2), (0, 1)) for i in range(nslots) for j in range(nslots)}
        self.Ll = bil(lam, lam, 2)
        self.eta = int(np.sum(self.Ll * self.Ml) % P)
        self.ok = self.eta != 0
        if not self.ok:
            return
        self.ie = inv(self.eta)
        self.phi = [int(np.sum(self.Ll * p) % P) for p in self.Pl]
        self.V5 = bil(lam, lam, 5)
        self.x = formvecs(lam, 1); self.y = formvecs(lam, 3); self.w = formvecs(lam, 2)
        self.wl = lowered(self.w, (0, 1))
        self.LU2 = np.array([[SF.LU((i, j)).T % P if i != j else np.zeros((32, 32), dtype=np.int64) for j in AX] for i in AX])
        lC = lam.dot(C) % P
        self.ke = sum(int(self.k[e]) * (lC.dot(G[e]) % P) for e in AX) % P
        self.kup = (ETA * self.k) % P
        self.CGk = sum(int(self.k[e]) * (C.dot(G[e]) % P) for e in AX) % P


def data(t, which):
    pt = LinePoint(t)
    if which == 'eta':
        return np.array([pt.eta])
    if which == 'B':
        return pt.Ll.reshape(-1)
    if which == 'b0':
        # D-vector field of b0 times k: 1/2 eta^-1 M_ab (l g^ab g^i D) d_i  -> vector sum M_ab k_i G^i G^a G^b lam
        V = np.zeros(32, dtype=np.int64)
        for a, b in itertools.permutations(AX, 2):
            if pt.Ml[a, b] == 0: continue
            for j in AX:
                if pt.k[j] == 0: continue
                V = (V + int(pt.Ml[a, b]) * int(pt.k[j]) % P * (G[j].dot(G[a]).dot(G[b]).dot(pt.lam) % P)) % P
        return V * inv(2) % P * pt.ie % P
    if which == 'b1a':
        return c_term(pt, b1a, 1, [0]).reshape(-1)
    if which in ('b1b', 'b1c1', 'b1c2'):
        return c_term(pt, {'b1b': b1b, 'b1c1': b1c1, 'b1c2': b1c2}[which], 1, [0])
    if which in ('b2a', 'b2b', 'b2c'):
        return c_term(pt, {'b2a': b2a, 'b2b': b2b, 'b2c': b2c}[which], 2, [0, 1]).reshape(-1)
    if which == 'b2':
        return sum(inv(3) * c_term(pt, f, 2, [0, 1]) for f in (b2a, b2b, b2c)).reshape(-1) % P
    if which in ('R0', 'R1', 'R2'):
        V1, c2, eta, Ll = TC.R_parts(pt, pt.lam, [0], [0, 1])
        if which == 'R0':
            return (pt.ie * ein([('ab', pt.Mu), ('b', pt.k)], 'a')) % P
        if which == 'R1':
            return V1.reshape(-1)
        return ein([('aij', c2), ('ijZ', pt.w)], 'aZ').reshape(-1)       # N-vector field per a
    if which == 'T':
        return TC.r3_rhs_alt(pt)
    if which.startswith('ck'):
        import C0004_ckb as CKB
        q = lambda a, b=1: a * inv(b) % P
        cT = dict(T1=q(1, 6), T2=q(1, 21), T3=q(-3, 14), T4=q(1, 18), T5=q(1, 2))     # C0004-ckb.json (b1 = 1)
        cU = dict(U1=q(-1, 18), U2=q(-1, 2))
        if which == 'ckb1':
            A, v = CKB.b1_ops(pt, c_term(pt, CKB.b1_piece, 1, [0]))
            return np.concatenate([A.reshape(-1), v]) % P
        if which == 'ckb2':
            return sum(cT[n] * CKB.dn(c_term(pt, f, 2, [0, 1])) for n, f, _, _ in CKB.TS).reshape(-1) % P
        if which == 'ckb3':
            S = sum(cU[n] * CKB.contract(c_term(pt, f, 3, [0, 1, 2])) for n, f, _, _ in CKB.US) % P
            return (S + S.T).reshape(-1) % P
    raise ValueError(which)


def pole_order(which, m, deg):
    """data(t) * t^m is a polynomial of degree <= deg; return (order of vanishing at 0, pole = m - order)."""
    ts = list(range(1, deg + 2))
    vals = [data(t, which) * pow(t, m, P) % P for t in ts]
    n = len(ts)
    # Lagrange / Vandermonde solve mod P for each component: coefficients c_0..c_deg
    V = nmod_mat([[pow(t, j, P) for j in range(n)] for t in ts], P)
    Vinv = V.inv()
    Y = np.array(vals) % P                    # n x comps
    comps = Y.shape[1]
    coeff = np.zeros((n, comps), dtype=np.int64)
    Vi = np.array([[int(Vinv[i, j]) for j in range(n)] for i in range(n)], dtype=np.int64)
    coeff = (Vi.dot(Y)) % P                   # entries < n*P^2 fine for small n
    nz = [j for j in range(n) if np.any(coeff[j])]
    order = nz[0] if nz else None
    return dict(op=which, m=m, degree_bound=deg, order_at_0=order, pole=None if order is None else m - order)


if __name__ == '__main__' and sys.argv[1:2] == ['ck']:
    # CK's complete b (1212.5175 eq. 2.30, coefficients of C0004-ckb.json): python C0004_poles.py ck
    t0 = time.time()
    res = []
    for w, m, d in [('ckb1', 2, 9), ('ckb2', 3, 10), ('ckb3', 4, 12)]:
        r = pole_order(w, m, d)
        res.append(r)
        print(r, round(time.time() - t0, 1), flush=True)
    json.dump(dict(prime=P, line='lambda(t) = e0 + t e7, lbar = e31 + e24', results=res), open('C0004-poles-ck.json' if P == 1048573 else 'C0004-poles-ck-p2.json', 'w'), indent=1)
elif __name__ == '__main__':
    t0 = time.time()
    specs = [('eta', 0, 3), ('B', 0, 3), ('b0', 1, 6), ('R0', 1, 4), ('R1', 2, 8), ('b1a', 2, 9), ('b1b', 2, 9), ('b1c1', 2, 9),
             ('b1c2', 2, 9), ('R2', 3, 11), ('b2', 3, 12), ('T', 3, 6)]
    res = []
    for w, m, d in specs:
        r = pole_order(w, m, d)
        res.append(r)
        print(r, round(time.time() - t0, 1), flush=True)
    json.dump(dict(prime=P, line='lambda(t) = e0 + t e7, lbar = e31 + e24', results=res), open('C0004-poles.json' if P == 1048573 else 'C0004-poles-p2.json', 'w'), indent=1)
