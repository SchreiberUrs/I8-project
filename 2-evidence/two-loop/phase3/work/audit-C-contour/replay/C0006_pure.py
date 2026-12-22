"""C6.2(f) (track C): is the q-vacuum class phi (and hence Psi_0) a pure spinor of the Clifford algebra acting on the
theta-Grassmann algebra, i.e. of Gaussian form  P(theta) exp(theta.L.theta)  with P a product of linear forms?

At a cone point lambda, G(thetat) = phi(thetat, lambda) in Lambda(C^8).  Pure  <=>  the annihilator
{v in C^16 : v.G = 0} (v ranging over thetat^j wedge and d/dthetat^j) has dimension 8.  The number r of linear factors
is dim(Ann cap span(thetat^j wedge)); then G = c (l_1...l_r) exp(B).  We also reconstruct B (2-form) and check
G = l_1 ... l_r exp(B) exactly, and test Psi_0 in Lambda(C^16) (annihilator dimension 16).
"""
import os as _os, sys
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import json, itertools
import numpy as np
from flint import nmod_mat
import C0006_halfsusy11 as H
from C0006_vacclass import cone_points, monval
import C0006_phi as F

P = H.P
NT = 8
D8 = 1 << NT


def G_at(terms, lam):
    G = np.zeros(D8, dtype=np.int64)
    for (S, m), c in terms:
        v = c * monval(m, lam) % P
        if not v:
            continue
        # thetat^{s1} ... thetat^{sk} with S sorted increasing -> mask, sign +1 (ordered product)
        mask = 0
        for j in S:
            mask |= 1 << j
        assert list(S) == sorted(S)
        G[mask] = (G[mask] + v) % P
    return G


def wedge(G, j, n=NT):
    out = np.zeros(1 << n, dtype=np.int64)
    for x in range(1 << n):
        if G[x] and not (x >> j) & 1:
            s = bin(x & ((1 << j) - 1)).count('1')
            out[x | (1 << j)] = (out[x | (1 << j)] + (G[x] if s % 2 == 0 else -G[x])) % P
    return out


def contract(G, j, n=NT):
    out = np.zeros(1 << n, dtype=np.int64)
    for x in range(1 << n):
        if G[x] and (x >> j) & 1:
            s = bin(x & ((1 << j) - 1)).count('1')
            out[x ^ (1 << j)] = (out[x ^ (1 << j)] + (G[x] if s % 2 == 0 else -G[x])) % P
    return out


def rank(cols):
    M = nmod_mat([[int(c[i]) for c in cols] for i in range(len(cols[0]))], P)
    return M.rank()


def kernel_vecs(cols):
    """null vectors of the matrix with given columns."""
    M = nmod_mat([[int(c[i]) for c in cols] for i in range(len(cols[0]))], P)
    Rr, rk = M.rref()
    n = len(cols)
    piv = [next(j for j in range(n) if int(Rr[i, j])) for i in range(rk)]
    free = [j for j in range(n) if j not in piv]
    out = []
    for f in free:
        v = [0] * n; v[f] = 1
        for i, pj in enumerate(piv):
            v[pj] = (-int(Rr[i, f])) % P
        out.append(v)
    return out


def exp2(B, n=NT):
    """exp of the 2-form sum_{i<j} B[i][j] t^i t^j in Lambda(C^n) (dense)."""
    E = np.zeros(1 << n, dtype=np.int64); E[0] = 1
    for i in range(n):
        for j in range(i + 1, n):
            if B[i][j] % P:
                E = (E + B[i][j] * wedge(wedge(E, j), i)) % P    # (1 + b t^i t^j) E ; t^i t^j even, commutes
    return E


def analyse(G):
    mult = [wedge(G, j) for j in range(NT)]
    der = [contract(G, j) for j in range(NT)]
    r_all = rank(mult + der)
    r_mult = rank(mult)
    ann = 16 - r_all
    nfac = NT - r_mult
    res = dict(annihilator_dim=ann, pure=(ann == 8), linear_factors=nfac,
               degrees=sorted(set(bin(x).count('1') for x in range(D8) if G[x])))
    if ann == 8 and nfac >= 1:
        # linear factors: l with l ^ G = 0
        ls = kernel_vecs(mult)
        Lprod = np.zeros(D8, dtype=np.int64); Lprod[0] = 1
        for l in ls:
            acc = np.zeros(D8, dtype=np.int64)
            for j in range(NT):
                if l[j]:
                    acc = (acc + l[j] * wedge(Lprod, j)) % P
            Lprod = acc
        # change basis so that the factors are coordinates is overkill; instead solve G = c Lprod ^ exp(B) for B
        # restricted to a complement: pick B supported on pairs (i,j) with i,j not in a pivot set of the factors.
        # Linear system: degree-(nfac+2) part of G = c Lprod ^ B  (B unknown, 28 entries), c from lowest degree.
        low = min(res['degrees'])
        idx = [x for x in range(D8) if bin(x).count('1') == low]
        cvals = [(G[x], Lprod[x]) for x in idx if Lprod[x]]
        c = cvals[0][0] * pow(int(cvals[0][1]), P - 2, P) % P
        assert all((g - c * lp) % P == 0 for g, lp in [(G[x], Lprod[x]) for x in idx])
        pairs = [(i, j) for i in range(NT) for j in range(i + 1, NT)]
        cols = [(c * wedge(wedge(Lprod, j), i)) % P for (i, j) in pairs]
        hi = [x for x in range(D8) if bin(x).count('1') == low + 2]
        A = nmod_mat([[int(col[x]) for col in cols] for x in hi], P)
        bvec = nmod_mat([[int(G[x])] for x in hi], P)
        # solve least: use rref of augmented
        Aug = nmod_mat([[int(col[x]) for col in cols] + [int(G[x])] for x in hi], P)
        Rr, rk = Aug.rref()
        npc = len(cols)
        piv = [next(j for j in range(npc + 1) if int(Rr[i, j])) for i in range(rk)]
        consistent = npc not in piv
        Bm = [[0] * NT for _ in range(NT)]
        if consistent:
            for i, pj in enumerate(piv):
                Bm[pairs[pj][0]][pairs[pj][1]] = int(Rr[i, npc])
            E = exp2(Bm)
            recon = np.zeros(D8, dtype=np.int64)
            # c * Lprod ^ E  (Lprod is homogeneous of degree nfac; wedge product of Lprod with E)
            for x in range(D8):
                if Lprod[x]:
                    for y in range(D8):
                        if E[y] and not (x & y):
                            # sign of t^x t^y reordered
                            s = 0
                            for b in range(NT):
                                if (y >> b) & 1:
                                    s += bin(x >> (b + 1)).count('1')
                            v = Lprod[x] * E[y] % P
                            recon[x | y] = (recon[x | y] + (v if s % 2 == 0 else -v)) % P
            recon = c * recon % P
            res['gaussian_reconstruction_exact'] = bool(np.all((recon - G) % P == 0))
        res['B_solvable'] = consistent
    return res


if __name__ == '__main__':
    d = json.load(open('C0006-phi%s.json' % H.SUF))
    terms = [((tuple(S), tuple(m)), c) for S, m, c in d['phi']]
    out = []
    for lam in cone_points(6, 4242):
        G = G_at(terms, lam)
        r = analyse(G)
        print(r, flush=True)
        out.append(r)
    # Psi_0 in Lambda(C^16): annihilator dimension
    Km = F.Kmat()
    lam = cone_points(1, 99)[0]
    Psi = F.superfield(terms, lam)
    cols = [F.g_mul_gen(Psi, i) for i in range(16)] + [F.g_der(Psi, i) for i in range(16)]
    # rank of 2^16 x 32 matrix: compress rows
    rng = np.random.default_rng(1)
    R = rng.integers(0, P, (64, 1 << 16))
    Mc = np.stack([(R.astype(np.float64).dot(c.astype(np.float64)) % P).astype(np.int64) for c in cols], axis=1) if False else None
    Mat = np.stack(cols, axis=1)            # 65536 x 32
    comp = np.zeros((64, 32), dtype=np.int64)
    for s in range(0, 1 << 16, 4096):
        comp = (comp + (R[:, s:s + 4096].astype(np.float64).dot(Mat[s:s + 4096].astype(np.float64)) % P).astype(np.int64)) % P
    rk = nmod_mat(comp.tolist(), P).rank()
    psi = dict(annihilator_dim_Lambda16=32 - rk, pure=(32 - rk == 16))
    print(psi)
    json.dump(dict(prime=P, phi_points=out, Psi0=psi), open('C0006-pure%s.json' % H.SUF, 'w'), indent=1)
