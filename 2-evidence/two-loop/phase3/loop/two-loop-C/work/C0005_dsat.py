"""C5.2(a') (track C): which CK operators can supply loop D^I in the 9 normal directions C^32 / T_lambda.

The regulated zero-mode 23-form (C0005_zeromodes) saturates the tangent directions T_lambda = span{lambda, g^ab lambda}
(the S-Berezin covectors), so a D^I along T_lambda integrates to zero.  At generic points (Spin(11) sampler) and with
all 23 r-directions, the number of normal directions reached by the D-vectors of:
  b0  (lbar g_ab lbar)(lambda g^ab g^i D) k_i       (random momenta k)
  b1  CK (DgD)-part  (antisymmetric 32x32 matrices, one per r-direction): image vectors
  b2  CK (omega g D)-part  (D.N matrices R[X,Z], one per pair of r-directions): D-vectors R[:,Z]
  R1  (MP - PM)^{ab,cd} (lambda g_bcd D)  (one per index a and r-direction)
Exact modular arithmetic, two primes.
"""
import os as _os, sys
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import json, itertools, time
import numpy as np
from C0004_bghost import *
import C0004_ckb as CK


class RPoint(Point):
    """Point with all 23 r-basis vectors as slots."""
    def __init__(self, seed):
        rng = np.random.default_rng(seed)
        self.lam = lam = SF.randpure(rng)
        self.lb = lb = SF.randpure(rng)
        rb = K.r_basis(lb)
        self.sl = [v % P for v in rb]
        nslots = len(self.sl)
        self.k = rng.integers(-3, 4, 11) % P
        self.Mu = bil(lb, lb, 2); self.Ml = lowered(self.Mu, (0, 1))
        self.Pl = [lowered(bil(lb, s, 2), (0, 1)) for s in self.sl]
        self.Bl = {}
        self.Ll = bil(lam, lam, 2)
        self.eta = int(np.sum(self.Ll * self.Ml) % P)
        self.ok = self.eta != 0
        self.ie = inv(self.eta)
        self.phi = [int(np.sum(self.Ll * p) % P) for p in self.Pl]
        self.V5 = bil(lam, lam, 5)
        self.x = formvecs(lam, 1); self.y = formvecs(lam, 3); self.w = formvecs(lam, 2)
        self.wl = lowered(self.w, (0, 1))
        lC = lam.dot(C) % P
        self.ke = sum(int(self.k[e]) * (lC.dot(G[e]) % P) for e in AX) % P
        self.kup = (ETA * self.k) % P
        self.CGk = sum(int(self.k[e]) * (C.dot(G[e]) % P) for e in AX) % P


def tangent_basis(lam):
    vs = [lam % P] + [SF.LU((a, b)).T.dot(lam) % P for a, b in itertools.combinations(AX, 2)]
    out = []
    for v in vs:
        if nmod_mat([list(map(int, x)) for x in out + [v]], P).rank() == len(out) + 1:
            out.append(v)
    return out


def normal_rank(T, vecs):
    rows = [list(map(int, v)) for v in T] + [list(map(int, v % P)) for v in vecs]
    return nmod_mat(rows, P).rank() - len(T)


def main(seeds=(1, 2)):
    t0 = time.time()
    out = {}
    for seed in seeds:
        pt = RPoint(seed)
        T = tangent_basis(pt.lam)
        res = dict(dim_T=len(T), r_directions=len(pt.sl))
        rng = np.random.default_rng(100 + seed)
        # b0
        vb0 = []
        for _ in range(11):
            kk = rng.integers(-3, 4, 11)
            v = np.zeros(32, dtype=np.int64)
            for a, b in itertools.permutations(AX, 2):
                if pt.Mu[a, b] == 0:
                    continue
                for i in AX:
                    if kk[i]:
                        v = (v + int(pt.Mu[a, b]) * int(kk[i] * ETA[i]) % P * (G[i].dot(G[a]).dot(G[b]).dot(pt.lam) % P)) % P
            vb0.append(v)
        res['b0'] = normal_rank(T, vb0)
        # R1: V1[a] for each r-direction (numerator; eta^-2 dropped)
        y = formvecs(pt.lam, 3); yl = lowered(y, (0, 1, 2))
        vr1 = []
        for s in range(len(pt.sl)):
            Pu = lowered(pt.Pl[s], (0, 1))
            L1u = (np.einsum('ab,cd->abcd', pt.Mu, Pu) - np.einsum('ab,cd->abcd', Pu, pt.Mu)) % P
            V = ein([('abcd', L1u), ('bcdZ', yl)], 'aZ')
            vr1 += [V[a] for a in AX]
        res['R1'] = normal_rank(T, vr1)
        # CK b1 DD part: A(s) = contract(K_s), K_s = c_term(b1_piece) on slot s; image vectors = columns
        vb1 = []
        for s in range(len(pt.sl)):
            Ks = c_term(pt, CK.b1_piece, 1, [s])
            A = CK.contract(Ks)
            vb1 += [A[:, j] for j in range(32)]
        res['b1_DD'] = normal_rank(T, vb1)
        # CK b2: D.N matrices for pairs of r-directions (a sample of pairs), D-vectors R[:, Z]
        cT = dict(T1=inv(6), T2=inv(21), T3=(-3) * inv(14) % P, T4=inv(18), T5=inv(2))
        vb2 = []
        pairs = [(i, j) for i in range(len(pt.sl)) for j in range(i + 1, len(pt.sl))]
        for (i, j) in [pairs[n] for n in rng.choice(len(pairs), 12, replace=False)]:
            R = sum(cT[n] * CK.dn(c_term(pt, f, 2, [i, j])) for n, f, _, _ in CK.TS) % P
            vb2 += [R[:, Z] for Z in range(32)]
        res['b2 (12 r-pairs)'] = normal_rank(T, vb2)
        res['R1 + b1_DD + b2'] = normal_rank(T, vr1 + vb1 + vb2)
        out[seed] = res
        print(seed, res, round(time.time() - t0, 1), flush=True)
    out['prime'] = P
    json.dump(out, open('C0005-dsat.json' if P == 1048573 else 'C0005-dsat-p2.json', 'w'), indent=1)
    return out


if __name__ == '__main__':
    main()
