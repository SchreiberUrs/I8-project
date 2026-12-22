"""C8.2 (track C): the SUSY-localized channel of the pentagon Ward word on A's line, exactly.

By the SUSY Ward identity (C0008_susyward) Omega(Q_{e1}...Q_{e19} X) = +-Omega^{[r_B]}(X): the chain with 19 extra
r-insertions (coordinate functions r^b, b in B, |B| = 19, of a basis of R_lbar) at the closing point.  The r-Berezin then
needs exactly 4 integrand r's, i.e. the m = 4 sector (C0005 C5.3; C0008_capacity), which is derivative-free:
  (i)  5 b0 + 4 loop-side R1 + 1 loop-side R0,   (ii) 4 b0 + 1 b1a (both D's) + 3 R1 + 2 R0,   R0 on every external.
All D's survive (9 + 23 U-rows saturate the 32 pi's), so every c-number chain factorizes (C0008_factor):
    STr = (-1)^{32*33/2} (-1)^{inv} det[pi-parts in chain order | U] * Itheta,   Itheta = int d^32 theta Psi_4 Psi_3 Psi_2 Psi_1 Lambda,
and the r-assignment is the eps-saturated sum (C0008_factor, sign rule checked by brute force).  Hence
    Omega_loc(t) = Itheta(t) * S(t),   S(t) = sum_patterns sum_sigma (signs) (coefficients) det[...]   (up to one global sign).
Conventions (all verified before): b = b0 - b1 + ... (C0005_bcheck), R = R0 - R1 + ... (C0005_sfcalc),
V(Psi) phi = (lambda g_ab lambda)(R^a Psi)(R^b phi), b0 = b0_vec(M_low/eta), R1 = V1num(P(r)) eta^-2, b1a = b1_ops(c_term).
Kinematics: A's cut (physical_gravitino_cut.momenta), chain  b(k0) V4 b(k4) V3 b(k3) V2 b(k2) V1 b(k1) V0 ; Lambda at V0.
Externals: Gaussian q-vacua Psi_0 (C0006) mapped to p_j by exact Pin frames; Lambda = (w.lambda)^2 E(theta), E the
q-vacuum Gaussian of p_0 frozen at a fixed cone point.  The zero-mode factor 1/det B (C0005, random omega-slice) is NOT
included (reported separately); U columns in C0005's x-basis.
Output: S(t) and Itheta(t) as exact rational functions (interpolation at many t, verified at extra points), and the
Laurent coefficients of Omega_loc at t = 0; controls Lambda -> physical leg, Lambda -> Q Lambda' (Itheta must vanish).
"""
import os as _os, sys
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import itertools, json, time
import numpy as np
from flint import nmod_mat, nmod_poly
from C0004_bghost import *                      # P (P20), G, C, AX, inv, bil, lowered, c_term
import C0004_ckb as CK
from C0005_bcheck import XPoint, b0_vec
from C0005_sfcalc import R_tensors
import C0005_zeromodes as ZM
import C0006_halfsusy11 as H
from C0006_vacclass import cone_points
import C0006_pure as PU
from C0006_pfaff import Gr, gauss_form, berezin_pf
import physical_gravitino_cut as fx

assert P == H.P, 'set P20 and C6_PRIME to the same prime'
ODD = list(range(1, 32, 2))
OIDX = {c: i for i, c in enumerate(ODD)}
ETA = np.array([[int(round(((G[a] @ G[b] + G[b] @ G[a]) // 2)[0, 0])) for b in range(11)] for a in range(11)])
SM = np.array(fx.SIG, dtype=np.int64)
g8 = Gr(8)


def unit(i, n=32):
    e = np.zeros(n, dtype=np.int64); e[i] = 1
    return e


def mmod(A, B):
    return (A.astype(object).dot(B.astype(object)) % P).astype(np.int64)


def dot(u, v):
    return int(np.array(u, dtype=object) @ ETA.astype(object) @ np.array(v, dtype=object)) % P


def Gam(v):
    return sum(int(v[a]) % P * G[a] for a in range(11)) % P


def Kof(k):
    return mmod(C % P, Gam(k))


def sqrt_mod(a):
    a %= P
    if a == 0:
        return 0
    if pow(a, (P - 1) // 2, P) != 1:
        return None
    q, s = P - 1, 0
    while q % 2 == 0:
        q //= 2; s += 1
    z = 2
    while pow(z, (P - 1) // 2, P) != P - 1:
        z += 1
    m, c, t, r = s, pow(z, q, P), pow(a, q, P), pow(a, (q + 1) // 2, P)
    while t != 1:
        i, t2 = 0, t
        while t2 != 1:
            t2 = t2 * t2 % P; i += 1
        b = pow(c, 1 << (m - i - 1), P)
        m, c, t, r = i, b * b % P, t * b * b % P, r * b % P
    return r


K0VEC = (unit(0, 11) + unit(5, 11)) % P


def frame(k_low, rng):
    """S with S^T K(k0) S = K(k_low) (exact mod P); via an intermediate null vector if k0 . k_low = 0."""
    if dot(K0VEC, k_low) != 0:
        return frame2(K0VEC, k_low, rng)
    while True:
        u = rng.integers(0, P, 11)
        nvec = (u - (dot(u, u) * inv(2 * dot(u, K0VEC)) % P) * K0VEC) % P      # null, generic
        if dot(nvec, K0VEC) and dot(nvec, k_low):
            S1 = frame2(K0VEC, nvec, rng)
            S2 = frame2(nvec, k_low, rng)
            S = mmod(S1, S2)
            assert np.all((mmod(mmod(S.T, Kof(K0VEC)), S) - Kof(k_low)) % P == 0)
            return S


def frame2(k_from, k_low, rng):
    """S with S^T K(k_from) S = K(k_low), both null with k_from . k_low != 0."""
    v = (k_from - k_low) % P
    K0m = Kof(k_from)
    for _ in range(200):
        r_, m_ = rng.integers(0, P, 11), rng.integers(0, P, 11)
        if dot(m_, k_low) == 0:
            continue
        w = (r_ - (dot(r_, k_low) * inv(dot(m_, k_low)) % P) * m_) % P
        sc = dot(v, v) * dot(w, w) % P
        sg = sqrt_mod(inv(sc)) if sc else None
        if sg:
            S = (sg * mmod(Gam(v), Gam(w))) % P
            assert np.all((mmod(mmod(S.T, K0m), S) - Kof(k_low)) % P == 0)
            return S
    raise RuntimeError('no frame')


def leg16(terms, lam):
    """q-vacuum Psi_0 at lambda in the 16 odd coordinates: (c, rows16, M16) with Psi_0 = c prod(rows.xi) exp(sum_{i<j} M xi xi)."""
    Gd = PU.G_at(terms, lam)
    c, ls, B, okg = gauss_form(g8, Gd)
    assert okg
    M = np.zeros((16, 16), dtype=np.int64)
    # -1/2 sum_j KAP_j theta^{e_j} theta^{f_j}
    i2 = inv(2)
    for j in range(H.NT):
        e, f = OIDX[H.EI[j]], OIDX[H.FI[j]]
        val = (-H.KAP[j] * i2) % P
        if e < f:
            M[e, f] = (M[e, f] + val) % P; M[f, e] = (M[f, e] - val) % P
        else:
            M[f, e] = (M[f, e] - val) % P; M[e, f] = (M[e, f] + val) % P
    # B(thetat') with thetat'^j = KAP_j theta^{f_j}
    for i in range(8):
        for j in range(i + 1, 8):
            bij = int(B[i][j]) % P
            if not bij:
                continue
            val = bij * H.KAP[i] % P * H.KAP[j] % P
            a, b = OIDX[H.FI[i]], OIDX[H.FI[j]]
            if a < b:
                M[a, b] = (M[a, b] + val) % P; M[b, a] = (M[b, a] - val) % P
            else:
                M[b, a] = (M[b, a] - val) % P; M[a, b] = (M[a, b] + val) % P
    rows = []
    for l in ls:
        r = np.zeros(16, dtype=np.int64)
        for j in range(8):
            r[OIDX[H.FI[j]]] = int(l[j]) * H.KAP[j] % P
        rows.append(r)
    return int(c), rows, M


def check_leg16(terms):
    """compare the Gaussian form with the dense superfield (C0006_phi.superfield) at one cone point."""
    import C0006_phi as F
    lam = cone_points(1, 4711)[0]
    c, rows, M = leg16(terms, lam)
    g = Gr(16)
    E = g.exp2([[int(x) for x in row] for row in M])
    T = c * E % P
    from C0006_pfaff import right_mul_gen
    for r in rows:
        acc = np.zeros(g.D, dtype=np.int64)
        for i in range(16):
            if r[i]:
                acc = (acc + int(r[i]) * right_mul_gen(g, T, i)) % P
        T = acc
    dense = F.superfield(terms, lam)
    return bool(np.all((T - dense) % P == 0))


class Setup:
    def __init__(self, seed=20261120, lbmode='generic', lamv=0, Aset=(0, 1, 2, 3)):
        self.lamv = lamv
        self.rng = np.random.default_rng(seed)
        d = json.load(open('C0006-phi%s.json' % H.SUF))
        self.terms = [((tuple(S), tuple(m)), c) for S, m, c in d['phi']]
        p, ks = fx.momenta(fx.vector({2: 3, 7: 5}))
        self.p_low = [(SM * np.array(v, dtype=np.int64)) % P for v in p]
        self.k_low = [(SM * np.array(v, dtype=np.int64)) % P for v in ks]
        self.frames = [frame(pl, self.rng) for pl in self.p_low]
        if lbmode == 'A':
            self.lb = (unit(31) + unit(24)) % P
        else:
            # exact integer pure spinor with generic (lbar g lbar): a Pin image G(v) G(w) (e31 + e24), v, w integer
            rl = np.random.default_rng(int(_os.environ.get('LBSEED', '424242')))
            v = rl.integers(-5, 6, 11); w = rl.integers(-5, 6, 11)
            Gv = sum(int(v[a]) * G[a].astype(object) for a in range(11))
            Gw = sum(int(w[a]) * G[a].astype(object) for a in range(11))
            base = (unit(31) + unit(24)).astype(object)
            self.lb_exact = Gv.dot(Gw.dot(base))
            self.lb_vw = (v.tolist(), w.tolist())
            self.lb = np.array([int(x) % P for x in self.lb_exact], dtype=np.int64)
        self.lbmode = lbmode
        self.l0, self.l1 = ZM.line_lambda()
        Gl = [G[a].dot(self.lb) % P for a in AX]
        xs = []
        for i in range(32):
            cand = Gl + xs + [unit(i)]
            if nmod_mat([list(map(int, v)) for v in cand], P).rank() == 9 + len(xs) + 1:
                xs.append(unit(i))
        self.xs = xs
        self.Upar = [ZM.u_map(self.lb, [self.l0, self.l1], x) for x in xs]
        # r basis of R_lbar; A (4 integrand directions) and B (19 extras)
        rows = [[int(x) for x in (self.lb.astype(object).dot(C.astype(object)).dot(G[a].astype(object)) % P)] for a in AX]
        Rr, rk = nmod_mat(rows, P).rref()
        piv = [next(j for j in range(32) if int(Rr[i, j])) for i in range(rk)]
        basis = []
        for f in [j for j in range(32) if j not in piv]:
            v = np.zeros(32, dtype=np.int64); v[f] = 1
            for i, pj in enumerate(piv):
                v[pj] = (-int(Rr[i, f])) % P
            basis.append(v)
        self.rbasis = basis
        self.A = list(Aset)
        self.B = [b for b in range(23) if b not in self.A]
        # Lambda: E(theta) = q-vacuum Gaussian of the p_0 frame frozen at a fixed cone point; w fixed
        self.lam_star = cone_points(1, 99991)[0]
        self.w = self.rng.integers(0, P, 32)
        self.y = [self.rng.integers(0, P, 32) for _ in range(3)]   # Lambda = (w.lambda)^2 (y1.th)(y2.th)(y3.th) Psi_0^{(p0)}(th, lam_star)
        self.v = self.rng.integers(0, P, 32)            # physical even control: q_v Psi_0^{(p0)}(theta, lambda(t))


    def lam(self, t):
        return (self.l0 + t * self.l1) % P

    def eta(self, t):
        lam = self.lam(t)
        return int(np.sum(bil(lam, lam, 2) * lowered(bil(self.lb, self.lb, 2), (0, 1))) % P)

    # ------------------------------------------------------------------ Itheta
    def leg32(self, j, lam):
        S = self.frames[j]
        lj = mmod(S, lam.reshape(32, 1)).reshape(32)
        c, rows, M = leg16(self.terms, lj)
        E = S[ODD, :]
        rows32 = [mmod(r.reshape(1, 16), E).reshape(32) for r in rows]
        M32 = mmod(mmod(E.T, M), E)
        return c, rows32, M32

    def apply_lin(self, c, rows, M, v, srow):
        """(v.d + s.theta) applied to c prod_i (l_i.theta) exp(1/2 theta M theta): list of (coef, rows, M) terms."""
        out = []
        r = len(rows)
        for i in range(r):
            lv = int(np.dot(rows[i].astype(object), v.astype(object)) % P)
            if lv:
                out.append(((-1) ** i * c * lv % P, [rows[k] for k in range(r) if k != i], M))
        mrow = mmod(v.reshape(1, 32), M % P).reshape(32)
        out.append(((-1) ** r * c % P, list(rows) + [mrow], M))
        out.append((c % P, [srow % P] + list(rows), M))
        return out

    def lambda_terms(self, t, mode):
        lam = self.lam(t)
        j0 = self.lamv
        wl = int(np.dot(self.w.astype(object), lam.astype(object)) % P)
        Kp = Kof(self.p_low[j0])
        if mode == 'Lambda':                                  # (w.lam)^2 (y1.th)(y2.th)(y3.th) Psi_0(lam_star): even
            c, rows, M = self.leg32(j0, self.lam_star)
            return [(c * wl % P * wl % P, [yy % P for yy in self.y] + list(rows), M)]
        if mode == 'Lambda_odd':
            c, rows, M = self.leg32(j0, self.lam_star)
            return [(c * wl % P * wl % P, list(rows), M)]
        if mode == 'physical':                                # q_v Psi_0(lambda(t)): Q-closed, physical, even
            c, rows, M = self.leg32(j0, lam)
            srow = mmod(self.v.reshape(1, 32), (inv(2) * Kp) % P).reshape(32)
            return self.apply_lin(c, rows, M, self.v % P, srow)
        if mode == 'exact':                                   # Q[(w.lam) Psi_0(lam_star)] = (w.lam) lam.D Psi_0(lam_star)
            c, rows, M = self.leg32(j0, self.lam_star)
            srow = mmod(lam.reshape(1, 32), ((-inv(2)) * Kp) % P).reshape(32)
            return self.apply_lin(c * wl % P, rows, M, lam % P, srow)
        raise ValueError(mode)

    def itheta(self, t, mode='Lambda'):
        lam = self.lam(t)
        fields = []
        for vj in (4, 3, 2, 1, 0):
            if vj == self.lamv:
                fields.append(self.lambda_terms(t, mode))
            else:
                c, rows, M = self.leg32(vj, lam)
                fields.append([(c, list(rows), M)])
        tot = 0
        for combo in itertools.product(*fields):
            ctot = 1
            rows_all, Mtot = [], np.zeros((32, 32), dtype=np.int64)
            for (c, rows, M) in combo:
                ctot = ctot * c % P
                rows_all += rows
                Mtot = (Mtot + M) % P
            if ctot:
                tot = (tot + ctot * berezin_pf([list(map(int, r)) for r in rows_all], Mtot.tolist(), 32)) % P
        return tot

    # ------------------------------------------------------------------ S(t)
    def S(self, t, collect=False):
        lam = self.lam(t)
        lb = self.lb
        A = self.A
        slots = [self.rbasis[a] for a in A]
        pts = {}

        def pt_k(klow):
            key = tuple(int(x) for x in klow)
            if key not in pts:
                pts[key] = XPoint(lam, lb, slots, klow)
            return pts[key]
        pt0 = pt_k(self.k_low[0])
        ie = pt0.ie
        Mu = pt0.Mu
        Llow = lowered(bil(lam, lam, 2), (0, 1))
        V1num, _, _ = R_tensors(Mu, [bil(lb, s, 2) for s in slots], lam)
        V1 = {a: V1num(bil(lb, self.rbasis[a], 2)) * ie % P * ie % P for a in A}        # [b, Z]
        A1 = {}
        for si, a in enumerate(A):
            Am, _ = CK.b1_ops(pt0, c_term(pt0, CK.b1_piece, 1, [si]))
            A1[a] = (-Am) % P                                                        # b = b0 - b1 + ...
        b0v = [b0_vec(pt_k(kl), pt_k(kl).ie * pt_k(kl).Ml % P) for kl in self.k_low]
        # vertex coefficients C_j[b] = sum_a Llow[a,b] ie (Mu p_j)[a]
        Cj = []
        for j in range(5):
            R0e = ie * (Mu.astype(object).dot(self.p_low[j].astype(object)) % P) % P
            Cj.append(np.array([int(sum(int(Llow[a, b]) * int(R0e[a]) for a in AX) % P) for b in AX], dtype=np.int64))
        loopR0 = [int(ie * int(sum(int(Cj[j][b]) * int((Mu.astype(object).dot(self.k_low[j].astype(object)) % P)[b])
                                   for b in AX) % P) % P) for j in range(5)]
        w = {(j, a): ((-1) * sum(int(Cj[j][b]) * V1[a][b] for b in AX)) % P for j in range(5) for a in A}
        Ucols = [(u[0] + t * u[1]) % P for u in self.Upar]
        # chain skeleton: b(k0) V4 b(k4) V3 b(k3) V2 b(k2) V1 b(k1) V0
        prop_order = [0, 4, 3, 2, 1]                # propagator momentum index at each b-position
        vert_order = [4, 3, 2, 1, 0]
        total = 0
        nterms = 0
        self.collected = []
        patterns = []
        for r0 in range(5):                         # (i)
            patterns.append(dict(b1a=None, R0=(r0,)))
        for ib in range(5):                         # (ii)
            for r0s in itertools.combinations(range(5), 2):
                patterns.append(dict(b1a=ib, R0=r0s))
        for pat in patterns:
            # items in chain order
            items = []
            coef = 1
            for pos in range(5):
                prop = prop_order[pos]
                if pat['b1a'] == prop:
                    items.append(('B1a',))
                else:
                    items.append(('D', b0v[prop]))
                vj = vert_order[pos]
                items.append(('F', 0 if vj == self.lamv else 1))  # Lambda is even; the legs are odd
                if vj in pat['R0']:
                    coef = coef * loopR0[vj] % P
                else:
                    items.append(('R1', vj))
            rops = [i for i, it in enumerate(items) if it[0] in ('R1', 'B1a')]
            assert len(rops) == 4
            for sigma in itertools.permutations(A, 4):
                sign = 1
                odd = 0
                cols = []
                dpos = []           # (column index, position) for inversion counting
                pair = None
                ri = 0
                for i, it in enumerate(items):
                    if it[0] == 'F':
                        odd += it[1]
                    elif it[0] == 'D':
                        cols.append(it[1]); dpos.append(i); odd += 1
                    elif it[0] == 'R1':
                        a = sigma[ri]; ri += 1
                        if odd % 2:
                            sign = -sign
                        cols.append(w[(it[1], a)]); dpos.append(i); odd += 1
                    else:
                        a = sigma[ri]; ri += 1
                        if odd % 2:
                            sign = -sign
                        pair = (len(cols), a, i)
                        dpos += [i, i]
                par_chain = odd % 2
                if (len(self.B) * par_chain) % 2:
                    sign = -sign
                perm = list(sigma) + list(self.B)
                if sum(1 for x in range(23) for y in range(x + 1, 23) if perm[x] > perm[y]) % 2:
                    sign = -sign
                # inversions: D-rows before odd fields (all fields odd)
                fpos = [i for i, it in enumerate(items) if it[0] == 'F' and it[1] == 1]
                invs = sum(sum(1 for f in fpos if f > dp) for dp in dpos)
                if invs % 2:
                    sign = -sign
                if pair is None:
                    M = np.stack(cols + Ucols, axis=1)
                    det = int(nmod_mat([[int(x) for x in row] for row in M], P).det())
                else:
                    idx, a, _ = pair
                    Cm = np.stack(cols + Ucols, axis=1)                 # 32 x 30, pair removed (inserted at idx)
                    # det[cols_<idx, e_X, a_X, cols_>idx, U] = det[cols(all 30 in order), e_X, a_X] (pair moved: even)
                    Nt = nmod_mat([[int(x) for x in Cm[:, j]] for j in range(Cm.shape[1])], P)   # 30 x 32
                    Rr, rk = Nt.rref()
                    pv = [next(j for j in range(32) if int(Rr[i, j])) for i in range(rk)]
                    free = [j for j in range(32) if j not in pv]
                    ns = []
                    for f in free:
                        v = np.zeros(32, dtype=np.int64); v[f] = 1
                        for i2_, pj in enumerate(pv):
                            v[pj] = (-int(Rr[i2_, f])) % P
                        ns.append(v)
                    if len(ns) != 2:
                        det = 0
                    else:
                        n1, n2 = ns
                        z1, z2 = unit(free[0]), unit(free[1])
                        Mz = np.concatenate([Cm, z1.reshape(32, 1), z2.reshape(32, 1)], axis=1)
                        dz = int(nmod_mat([[int(x) for x in row] for row in Mz], P).det())
                        den = (int(n1 @ z1) * int(n2 @ z2) - int(n1 @ z2) * int(n2 @ z1)) % P
                        kap = dz * inv(den) % P
                        Aa = A1[a]
                        val = (int(n1.astype(object) @ Aa.astype(object) @ n2.astype(object)) -
                               int(n2.astype(object) @ Aa.astype(object) @ n1.astype(object))) % P
                        det = kap * val % P
                total = (total + sign * coef % P * det) % P
                nterms += 1
                if collect:
                    self.collected.append(dict(items=items, sigma=sigma, sign=sign, inv=invs % 2, coef=coef, det=det,
                                               w=w, b0v=b0v, A1=A1, Ucols=Ucols, pair=pair))
        return total, nterms


def interp_check(f, ts_fit, ts_chk, shift):
    """f(t) * t^shift is a polynomial: interpolate on ts_fit, verify on ts_chk; returns coefficient list."""
    xs = [int(t) for t in ts_fit]
    ys = [f[t] * pow(t, shift, P) % P for t in ts_fit]
    poly = nmod_poly.interpolate(xs, ys, P) if hasattr(nmod_poly, 'interpolate') else None
    if poly is None:
        # Lagrange via Vandermonde solve
        n = len(xs)
        V = nmod_mat([[pow(x, e, P) for e in range(n)] for x in xs], P)
        bvec = nmod_mat([[y] for y in ys], P)
        sol = V.solve(bvec)
        coeffs = [int(sol[i, 0]) for i in range(n)]
    else:
        coeffs = [int(c) for c in poly.coeffs()]
    ok = all(sum(c * pow(t, e, P) for e, c in enumerate(coeffs)) % P == f[t] * pow(t, shift, P) % P for t in ts_chk)
    while coeffs and coeffs[-1] == 0:
        coeffs.pop()
    return coeffs, ok


if __name__ == '__main__':
    t0 = time.time()
    st = Setup(lbmode=_os.environ.get('LBMODE', 'generic'), lamv=int(_os.environ.get('LAMV', '0')),
               Aset=tuple(int(x) for x in _os.environ.get('ASET', '0,1,2,3').split(',')))
    lbseed = _os.environ.get('LBSEED', '424242')
    SUFX = '' if (st.lamv == 0 and st.A == [0, 1, 2, 3] and st.lbmode == 'generic' and lbseed == '424242') else \
        '-v%d-A%s-%s%s' % (st.lamv, ''.join('%02d' % a for a in st.A), st.lbmode, '' if lbseed == '424242' else '-s' + lbseed)
    legok = check_leg16(st.terms)
    print('leg Gaussian form = dense superfield:', legok, round(time.time() - t0, 1), flush=True)
    Om = np.random.default_rng(2026112005).integers(-5, 6, (23, 32)) % P       # C0005's omega-slice
    NS, NI = int(_os.environ.get('NS_PTS', '110')), 24
    ts = list(range(2, 2 + NS + 8))
    Svals, Ivals, Bvals = {}, {}, {}
    Ictrl = {'physical': {}, 'exact': {}}
    for i, t in enumerate(ts):
        Svals[t], nterm = st.S(t)
        Ucols = [(u[0] + t * u[1]) % P for u in st.Upar]
        Bvals[t] = int(nmod_mat([[int(x) for x in row] for row in mmod(Om, np.stack(Ucols, axis=1))], P).det())
        if i < NI + 6:
            Ivals[t] = st.itheta(t)
            if i < 8:
                Ictrl['physical'][t] = st.itheta(t, 'physical')
                Ictrl['exact'][t] = st.itheta(t, 'exact')
        if i % 10 == 0:
            print('t', t, 'S', Svals[t], 'terms', nterm, 'I', Ivals.get(t), round(time.time() - t0, 1), flush=True)
    Scoef, Sok = interp_check(Svals, ts[:NS], ts[NS:], 25)
    Icoef, Iok = interp_check(Ivals, ts[:NI], ts[NI:NI + 6], 0)
    Bcoef, Bok = interp_check(Bvals, ts[:40], ts[40:46], 0)
    print('det B (C0005 omega-slice) polynomial: degree', len(Bcoef) - 1, 'verified', Bok, 'lowest power',
          next((e for e, c in enumerate(Bcoef) if c), None))
    print('S*t^25 polynomial: degree', len(Scoef) - 1, 'verified', Sok, '; lowest nonzero power',
          next((e for e, c in enumerate(Scoef) if c), None))
    print('Itheta polynomial: degree', len(Icoef) - 1, 'verified', Iok)
    ctrl = {k: all(v == 0 for v in d.values()) for k, d in Ictrl.items()}
    print('controls (Itheta == 0):', ctrl)
    # Laurent of Omega_loc = Itheta * S at t = 0: (sum I_e t^e)(sum S_e t^{e-25})
    prod = {}
    for e1, c1 in enumerate(Icoef):
        for e2, c2 in enumerate(Scoef):
            if c1 and c2:
                prod[e1 + e2 - 25] = (prod.get(e1 + e2 - 25, 0) + c1 * c2) % P
    laurent = {e: v for e, v in sorted(prod.items()) if v}
    neg = {e: v for e, v in laurent.items() if e < 0}
    print('Omega_loc Laurent: leading power', min(laurent) if laurent else None, ' coefficients t^-k (k>=5):',
          {e: v for e, v in neg.items() if e <= -5})
    # with the zero-mode factor 1/det B: Laurent of Omega_loc / det B (power series division at t = 0)
    vB = next((e for e, c in enumerate(Bcoef) if c), None)
    def series_div(num, den, nterms):
        # num, den: dicts power -> coeff; den lowest power v with unit coefficient; returns Laurent dict
        dmin = min(e for e in den if den[e]); d0 = den[dmin]; idd = inv(d0)
        nmin = min(num) if num else 0
        out_ = {}
        rem = dict(num)
        for k in range(nterms):
            e = nmin + k
            c = rem.get(e, 0) % P
            q = c * idd % P
            if q:
                out_[e - dmin] = q
                for de, dc in den.items():
                    rem[e + de - dmin] = (rem.get(e + de - dmin, 0) - q * dc) % P
        return out_
    withB = series_div(laurent, {e: c for e, c in enumerate(Bcoef) if c}, 40) if laurent else {}
    print('Omega_loc / det B Laurent: leading power', min(withB) if withB else None,
          ' coefficients t^-k (k>=5):', {e: v for e, v in sorted(withB.items()) if e <= -5})
    out = dict(prime=P, line='lambda = e0 + t e7', lbar=st.lbmode, lbar_exact=[int(x) for x in st.lb_exact] if st.lbmode != 'A' else 'e31+e24',
               placement='Lambda at vertex LAMV', eta_t1=st.eta(1),
               A=st.A, B_size=len(st.B), leg_check=legok, detB_coeffs=Bcoef, detB_verified=Bok,
               laurent_Omega_loc_over_detB={str(k): v for k, v in sorted(withB.items())},
               S_times_t25_coeffs=Scoef, S_verified=Sok, Itheta_coeffs=Icoef, Itheta_verified=Iok,
               controls_Itheta_zero=ctrl, laurent_Omega_loc={str(k): v for k, v in laurent.items()},
               seconds=round(time.time() - t0, 1))
    out['lamv'] = st.lamv
    json.dump(out, open('C0008-localized%s%s.json' % (SUFX, H.SUF), 'w'), indent=1)
