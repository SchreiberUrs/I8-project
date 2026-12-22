"""C5.2(b2) (track C): the complete CK b-ghost (1212.5175 eq. 2.30, C0004 normalisation) acting on an actual on-shell
external superfield, and the superfield-level identity  Q(b U) = 0  (= {Q,b}U - b QU = box U = 0 on shell), order by
order in r (r^0 .. r^3), with the four orders' coefficients c0..c3 free.

b U uses every operation the loop engine needs on a propagator:
  b0: D-vector action (momentum in the vector);  b1: (D g D) via two unit-vector D-actions, and N d via an exact
  lambda-derivative;  b2: (omega g D) via a rank decomposition R = sum_k a_k (x) w_k and lambda-derivatives of D_{a_k} U;
  b3: (omega g omega) via S = sum_k c_k w_k (x) w_k and exact second lambda-derivatives (U is cubic in lambda).
q acts through the lambda slot; s acts on the lbar-dependence of b's coefficients (C0004's s_term).
Expected: a one-dimensional null space, (c0, c1, c2, c3) = (1, +-1, +-1, +-1) (signs = r-ordering conventions).
"""
import os as _os, sys
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import itertools, json, time
import numpy as np
from C0004_bghost import *
import C0004_ckb as CK
from C0005_sfcalc import Setup, SQ

CT = dict(T1=inv(6), T2=inv(21), T3=(-3) * inv(14) % P, T4=inv(18), T5=inv(2))
CU = dict(U1=(-1) * inv(18) % P, U2=(-1) * inv(2) % P)


class XPoint(Point):
    """C0004 Point built from explicit (lambda, lbar, r-slots, k)."""
    def __init__(self, lam, lb, slots, k):
        self.lam, self.lb, self.sl = lam % P, lb % P, [s % P for s in slots]
        nslots = len(slots)
        self.k = np.array(k, dtype=np.int64) % P
        self.Mu = bil(self.lb, self.lb, 2); self.Ml = lowered(self.Mu, (0, 1))
        self.Pl = [lowered(bil(self.lb, s, 2), (0, 1)) for s in self.sl]
        self.Bl = {(i, j): lowered(bil(self.sl[i], self.sl[j], 2), (0, 1)) for i in range(nslots) for j in range(nslots)}
        self.Ll = bil(self.lam, self.lam, 2)
        self.eta = int(np.sum(self.Ll * self.Ml) % P)
        self.ok = self.eta != 0
        self.ie = inv(self.eta)
        self.phi = [int(np.sum(self.Ll * p) % P) for p in self.Pl]
        self.V5 = bil(self.lam, self.lam, 5)
        self.x = formvecs(self.lam, 1); self.y = formvecs(self.lam, 3); self.w = formvecs(self.lam, 2)
        self.wl = lowered(self.w, (0, 1))
        lC = self.lam.dot(C) % P
        self.ke = sum(int(self.k[e]) * (lC.dot(G[e]) % P) for e in AX) % P
        self.kup = (ETA * self.k) % P
        self.CGk = sum(int(self.k[e]) * (C.dot(G[e]) % P) for e in AX) % P


def b0_vec(pt, Mmat):
    """1/2 eta^-1 M_ab k_j G^j G^a G^b lambda for a lowered 2-form Mmat (M, or its s-derivative)."""
    V = np.zeros(32, dtype=np.int64)
    for a, b in itertools.permutations(AX, 2):
        if Mmat[a, b] == 0:
            continue
        for j in AX:
            if pt.k[j] == 0:
                continue
            V = (V + int(Mmat[a, b]) * int(pt.k[j]) % P * (G[j].dot(G[a]).dot(G[b]).dot(pt.lam) % P)) % P
    return V * inv(2) % P


def rank_decomp(R):
    """R (32x32) = sum_k outer(a_k, w_k) exactly mod P (Gaussian elimination on rows)."""
    A = nmod_mat([[int(x) for x in row] for row in R], P)
    E, rk = A.rref()
    W = [np.array([int(E[i, j]) for j in range(32)], dtype=np.int64) for i in range(rk)]
    piv = [next(j for j in range(32) if int(E[i, j])) for i in range(rk)]
    a = [R[:, p] % P for p in piv]              # R = sum_i R[:, piv_i] (x) W_i
    return list(zip(a, W))


def sym_decomp(S):
    """symmetric S = sum_k c_k w_k (x) w_k (LDL^T mod P, with pivoting by symmetric swaps)."""
    S = S.copy() % P
    n = S.shape[0]
    out = []
    idx = list(range(n))
    work = S.astype(object)
    while True:
        dg = [i for i in range(n) if work[i, i] % P]
        if not dg:
            # no diagonal pivot: use x -> e_i + e_j on an off-diagonal entry
            off = [(i, j) for i in range(n) for j in range(i + 1, n) if work[i, j] % P]
            if not off:
                break
            i, j = off[0]
            T = np.eye(n, dtype=object); T[j, i] = 1                     # basis change e_i -> e_i + e_j
            # handle by direct rank-2 split: w w^T with w = e_i + e_j trick
            u = np.zeros(n, dtype=object); u[i] = 1; u[j] = 1
            v = np.zeros(n, dtype=object); v[i] = 1; v[j] = P - 1
            c = work[i, j] * inv(2) % P
            # S_ij (e_i e_j^T + e_j e_i^T) = c (u u^T - v v^T)
            for (vec, cc) in ((u, c), (v, (P - c) % P)):
                out.append((int(cc), np.array([int(x) for x in vec], dtype=np.int64)))
            work = (work - c * (np.outer(u, u) - np.outer(v, v))) % P
            continue
        i = dg[0]
        d = int(work[i, i])
        col = work[:, i].copy()
        w = np.array([int(x) * inv(d) % P for x in col], dtype=np.int64)
        out.append((d, w))
        work = (work - d * np.outer(w.astype(object), w.astype(object))) % P
    return out


class BAction:
    def __init__(self, seed, nbase=4, nr=3):
        self.st = st = Setup(seed, 0, nbase, nr)
        self.lbx = st.lb
        self.pt = XPoint(st.lam, st.lb, st.rs, st.plow)
        self.cache = {}

    # ---- b-tensors at given r-slots (C0004 conventions, my units)
    def b0_D(self):
        return b0_vec(self.pt, (self.pt.ie * self.pt.Ml) % P)

    def b0_D_s(self, s):
        pt = self.pt
        i = pt.ie
        sM = ((-i * i % P) * (2 * pt.phi[s]) % P * pt.Ml + 2 * i * pt.Pl[s]) % P
        return b0_vec(pt, sM)

    def b1_ops(self, slots, s_form=False):
        pt = self.pt
        K = s_term(pt, CK.b1_piece, 1, slots) if s_form else c_term(pt, CK.b1_piece, 1, slots)
        return CK.b1_ops(pt, K)

    def b2_R(self, slots, s_form=False):
        pt = self.pt
        f = (lambda fn: s_term(pt, fn, 2, slots)) if s_form else (lambda fn: c_term(pt, fn, 2, slots))
        return sum(CT[n] * CK.dn(f(fn)) for n, fn, _, _ in CK.TS) % P

    def b3_S(self, slots):
        pt = self.pt
        S = sum(CU[n] * CK.contract(c_term(pt, fn, 3, slots)) for n, fn, _, _ in CK.US) % P
        return (S + S.T) * inv(2) % P

    # ---- actions on U as theta-forms (functions of ordered slot lists)
    def act_D(self, v):
        st = self.st
        return lambda T: st.D(v, T, st.U)

    def act_DD(self, A):
        st = self.st
        nz = [(X, Y) for X in range(32) for Y in range(32) if A[X, Y] % P]
        byX = {}
        for X, Y in nz:
            byX.setdefault(X, np.zeros(32, dtype=np.int64))[Y] = A[X, Y] % P

        def F(T):
            out = 0
            for X, row in byX.items():
                eX = np.zeros(32, dtype=np.int64); eX[X] = 1
                out = (out + st.D(eX, T, lambda T2, r=row: st.D(r, T2, st.U))) % P
            return out
        return F

    def act_N(self, v):
        st = self.st
        return lambda T: st.dU(v, T)

    def engine_at(self, lam_t):
        key = tuple(int(x) for x in lam_t)
        if key not in self.cache:
            st = self.st
            units = [np.eye(32, dtype=np.int64)[X] for X in range(32)]
            self.cache[key] = st.S3.Engine(P, lam_t, st.base + [st.lam] + units, st.plow, sQ=SQ, consts=st.consts, c3=st.c3)
        return self.cache[key]

    def act_omegaD(self, R):
        """sum_{X,Z} R[X,Z] D_X d_Z U = sum_k D_{a_k} (w_k . d) U.  Per term k, four small engines (lambda + tau w_k,
        tau = 0..3) with the D-vector a_k as one extra slot; values memoised per slot list; engines discarded."""
        st = self.st
        terms = rank_decomp(R)
        memo = {}

        def compute(Ts):
            need = [T for T in Ts if tuple(T) not in memo]
            if not need:
                return
            acc = {tuple(T): 0 for T in need}
            ia = st.nb + 1
            for a, w in terms:
                vals = {tuple(T): [] for T in need}
                for tau in range(4):
                    E = st.S3.Engine(P, (st.lam + tau * w) % P, st.base + [st.lam, a % P], st.plow, sQ=SQ,
                                     consts=st.consts, c3=st.c3)
                    for T in need:
                        out = st.U([ia] + list(T), E)
                        for pos, i in enumerate(T):
                            rest = [j for j in T if j != i]
                            term = st.m(a, st.slotvec(i)) * st.U(rest, E) % P
                            out = (out + (term if pos % 2 == 0 else -term)) % P
                        vals[tuple(T)].append(out)
                    del E
                for T in need:
                    f0, f1, f2, f3 = vals[tuple(T)]
                    acc[tuple(T)] = (acc[tuple(T)] + (-11 * f0 + 18 * f1 - 9 * f2 + 2 * f3) * inv(6)) % P
            memo.update(acc)

        def F(T):
            if tuple(T) not in memo:
                compute([T])
            return memo[tuple(T)]
        F.compute = compute
        return F

    def act_omegaomega(self, S):
        st = self.st
        terms = sym_decomp(S)

        def F(T):
            out = 0
            for c, w in terms:
                vals = []
                for tau in range(4):
                    if tau == 0:
                        vals.append(st.U(T))
                    else:
                        key = (tuple(int(x) for x in w), tau)
                        if key not in st.mcache:
                            st.mcache[key] = st.S3.Engine(P, (st.lam + tau * w) % P, st.base + [st.lam], st.plow, sQ=SQ,
                                                          consts=st.consts, c3=st.c3)
                        vals.append(st.U(T, st.mcache[key]))
                f0, f1, f2, f3 = vals
                out = (out + c * ((2 * f0 - 5 * f1 + 4 * f2 - f3) % P)) % P
            return out
        return F


def needed_lists(subs, iL):
    out = []
    for S in subs:
        out.append([iL] + list(S))
        for i in S:
            out.append([j for j in S if j != i])
    seen, res = set(), []
    for T in out:
        if tuple(T) not in seen:
            seen.add(tuple(T)); res.append(T)
    return res


def rows_for(seed, nbase=4):
    ba = BAction(seed, nbase, nr=3)
    st = ba.st
    subs = [list(c) for n in range(1, nbase + 1) for c in itertools.combinations(range(nbase), n)]
    rows = []
    t0 = time.time()
    # r^0: q (b0 U)
    F0 = ba.act_D(ba.b0_D())
    for S in subs:
        rows.append(('r0', [st.Dlam(S, F0), 0, 0, 0]))
    print('  r0', round(time.time() - t0, 1), flush=True)
    # r^1, slot 0:  q(b1 U)(0) and s(b0 U)(0)
    A1, v1 = ba.b1_ops([0])
    Fq = lambda T: (ba.act_DD(A1)(T) + ba.act_N(v1)(T)) % P
    Fs = ba.act_D(ba.b0_D_s(0))
    for S in subs:
        rows.append(('r1', [Fs(S), st.Dlam(S, Fq), 0, 0]))
    print('  r1', round(time.time() - t0, 1), flush=True)
    st.E.F.clear(); ba.cache.clear(); st.mcache.clear()          # memory: field caches are per order
    # r^2, slots (0,1):  q(b2 U) and s(b1 U)
    R2 = ba.b2_R([0, 1])
    As, vs = ba.b1_ops([0, 1], s_form=True)
    Fq2 = ba.act_omegaD(R2)
    Fq2.compute(needed_lists(subs, st.iL))
    Fs1 = lambda T: (ba.act_DD(As)(T) + ba.act_N(vs)(T)) % P
    for S in subs:
        rows.append(('r2', [0, Fs1(S), st.Dlam(S, Fq2), 0]))
    print('  r2', round(time.time() - t0, 1), flush=True)
    st.E.F.clear(); ba.cache.clear(); st.mcache.clear()
    # r^3, slots (0,1,2):  q(b3 U) and s(b2 U)
    S3m = ba.b3_S([0, 1, 2])
    Rs = ba.b2_R([0, 1, 2], s_form=True)
    Fq3 = ba.act_omegaomega(S3m)
    Fs2 = ba.act_omegaD(Rs)
    Fs2.compute(subs)
    for S in subs:
        rows.append(('r3', [0, 0, Fs2(S), st.Dlam(S, Fq3)]))
    print('  r3', round(time.time() - t0, 1), flush=True)
    return rows


def solve(rows):
    names = ['c0', 'c1', 'c2', 'c3']
    A = [r for _, r in rows if any(x % P for x in r)]
    if not A:
        return 0, [], 0
    R, rk = nmod_mat(A, P).rref()
    piv = [next(j for j in range(4) if int(R[i, j])) for i in range(rk)]
    free = [j for j in range(4) if j not in piv]
    sols = []
    for f in free:
        v = [0] * 4; v[f] = 1
        for i, pj in enumerate(piv):
            v[pj] = (-int(R[i, f])) % P
        if v[0]:
            iv = inv(v[0]); v = [x * iv % P for x in v]
        sols.append({names[j]: rat(v[j]) for j in range(4) if v[j]})
    return rk, sols, len(A)


if __name__ == '__main__':
    t0 = time.time()
    allrows, per = [], {}
    nb = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    for seed in (1, 2):
        r = rows_for(seed, nb)
        nz = {o: sum(1 for oo, x in r if oo == o and any(v % P for v in x)) for o in ('r0', 'r1', 'r2', 'r3')}
        rk, sols, n = solve(r)
        per[seed] = dict(nonzero_rows_by_order=nz, rank=rk, null_space=sols)
        print(seed, per[seed], round(time.time() - t0, 1), flush=True)
        allrows += r
    rk, sols, n = solve(allrows)
    out = dict(prime=P, nbase=nb, per_point=per, joint=dict(rows=n, rank=rk, null_space=sols),
               expected='(c0, c1, c2, c3) = (1, +-1, +-1, +-1) in the C0004 normalisation of CK b0..b3',
               seconds=round(time.time() - t0, 1))
    print(json.dumps(out, indent=1))
    json.dump(out, open(('C0005-bcheck' if P == 1048573 else 'C0005-bcheck-p2') + ('' if nb == 4 else '-nb%d' % nb) + '.json', 'w'), indent=1)
