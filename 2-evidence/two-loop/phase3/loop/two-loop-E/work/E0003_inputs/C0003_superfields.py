"""C3.2 (track C): exact theta-expansion of the linearized 11D supergravity superfields and of U = C_{lambda lambda lambda}.

Recursion: Ben-Shahar--Guillen, arXiv:2305.19898v1, eqs. (3.22), (3.24), (3.25), (4.11)-(4.20) (Harnad-Shnider-like
gauge), read for this purpose; nothing is copied into deliverables beyond equation numbers.  Implemented in A's
Clifford frame (A0017_physical_cut: G^a upper gammas, {G^a,G^b} = 2 S_ab, charge form C, C^2 = -1).

Convention dictionary (derived in NOTE-C-0003-3):
  their C_{ab} = C,  C^{ab} = C^{-1} = -C;  (gamma^a)_{alpha beta} = C G^a,  (gamma^a)^{alpha beta} = G^a C;
  their metric eta = -S  (forced by their Clifford relation with real C);
  k-form, both spinor indices down:   LL(A) = s_k C G^A,  s_k = (-1)^floor((k-1)/2);
  k-form, index structure _alpha^beta: LU(A) = LL(A) C        ("raise/lower the right-most index", their A.17);
  spinor product of an even form (their A.18): (x gamma^A y) = x^T LU(A) C y = -x^T LL(A) y; odd form: x^T LL(A) y.
  Q = lambda^alpha (d_alpha + sQ/2 (gamma^a theta)_alpha k_a), d_a -> k_a (formal plane wave, exact rationals).

Representation: a theta^n component F_n(theta) = f(theta,...,theta)/n! is evaluated as the alternating n-form f on
test spinors ("slots").  A recursion X_n = (c/n')(theta M) Y_{n-1} becomes x = (c/n') M ^ y with
(M ^ y)(u_1..u_n) = sum_i (-1)^(i-1) M(u_i) y(u_1..^u_i..u_n).  Q acts as iota_lambda + (sQ/2) k.(lambda gamma theta) ^.
Fields are stored for every subset of slots (bitmask), so no 2^32-dimensional object is formed.  Arithmetic is
exact in Z/P (P < 2^24, two primes); rational coefficients enter through modular inverses.  Polarisations carry a
trailing batch axis; everything is linear in them.
"""
import os as _os, sys as _sys
_A = _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..', 'two-loop-A', 'work')
if _os.path.isdir(_A):
    _sys.path.insert(0, _os.path.abspath(_A))
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))

import itertools
import numpy as np
import C0002_kernels as K

AX = range(11)
G = [g.astype(np.int64) for g in K.G]
S = np.array(K.S, dtype=np.int64)
ETA = -S                                       # their metric (diagonal)
C = K.C.astype(np.int64)
I32 = np.eye(32, dtype=np.int64)
PRIMES = (16777213, 16777199)


class _Exact:
    """Sentinel modulus: exact rational arithmetic (x % EXACT == x, EXACT - 1 == -1)."""
    def __rmod__(self, x):
        return x

    def __sub__(self, n):
        return -n

    def __repr__(self):
        return 'EXACT'


EXACT = _Exact()

TRIPS = list(itertools.combinations(AX, 3))
QUADS = list(itertools.combinations(AX, 4))
TRIX = {t: i for i, t in enumerate(TRIPS)}


def psign(p):
    return (-1) ** sum(a > b for i, a in enumerate(p) for b in p[i + 1:])


_BL = {}


def blade(idx):
    """G^{a1..ak} for distinct indices (product in the given order = antisymmetrised product); None if repeated."""
    idx = tuple(idx)
    if len(set(idx)) < len(idx):
        return None
    key = tuple(sorted(idx))
    if key not in _BL:
        m = I32
        for a in key:
            m = m.dot(G[a])
        _BL[key] = m
    return psign([key.index(x) for x in idx]) * _BL[key]


def s_k(k):
    return (-1) ** ((k - 1) // 2)


def LL(idx):
    b = blade(idx)
    return None if b is None else s_k(len(idx)) * C.dot(b)


def LU(idx):
    b = LL(idx)
    return None if b is None else b.dot(C)


# ---------------------------------------------------------------- k-dependent constant tensors (exact integers x 72)
def build_KT(k, parts=(1, 1)):
    """KT[a, t] = 24 * sum_b k_b T_a^{b t} (LU matrices), returned with its denominator 288.
    T_a^{bcde} = (1/36) [ delta_a^[b g^cde] + (1/8) g_a^bcde ]  (eq. 3.22 with the overall 1/36 multiplying the bracket;
    the bracket reading is forced by exact Q-closure, see closure_fit in the replay)."""
    KT = np.zeros((11, len(TRIPS), 32, 32), dtype=np.int32)
    for a in AX:
        for t, trip in enumerate(TRIPS):
            M = np.zeros((32, 32), dtype=np.int64)
            for b in AX:
                if k[b] == 0 or b in trip:
                    continue
                idx4 = (b,) + trip
                five = LU((a,) + idx4)
                if five is not None and parts[1]:
                    M += parts[1] * ETA[a] * five * k[b]                  # 288 * (1/36) * (1/8) = 1
                for pos in range(4):
                    if idx4[pos] == a and parts[0]:
                        rest = idx4[:pos] + idx4[pos + 1:]
                        M += parts[0] * 2 * (-1) ** pos * LU(rest) * k[b]  # 288 * (1/36) * (1/4) = 2
            KT[a, t] = 24 * M
    return KT, 288                                              # KT_true = KT / 288


def build_KR(k, parts=(1, 1)):
    """KR[c, d, t] = 24 * sum_e k_e R_{cd}^{e t} (both spinor indices down), denominator 144.
    R_cd^{efgl} = (1/6) [ delta_c^[e delta_d^f g^gl] + (1/24) g_cd^efgl ]  (eq. 3.24, bracket reading forced by closure)."""
    KR = np.zeros((11, 11, len(TRIPS), 32, 32), dtype=np.int32)
    for c in AX:
        for d in AX:
            if c == d:
                continue
            for t, trip in enumerate(TRIPS):
                M = np.zeros((32, 32), dtype=np.int64)
                for e in AX:
                    if k[e] == 0 or e in trip:
                        continue
                    idx4 = (e,) + trip
                    six = LL((c, d) + idx4)
                    if six is not None and parts[1]:
                        M += parts[1] * ETA[c] * ETA[d] * six * k[e]          # 144 * (1/6) * (1/24) = 1
                    # (1/6) delta_c^[e delta_d^f g^gl], unit-weight antisymmetrisation over 4 indices
                    if c not in idx4 or d not in idx4 or not parts[0]:
                        continue
                    for perm in itertools.permutations(range(4)):
                        q = tuple(idx4[i] for i in perm)
                        if q[0] == c and q[1] == d:
                            M += parts[0] * psign(perm) * LL(q[2:]) * k[e]   # 144 * (1/6) * (1/24) = 1
                KR[c, d, t] = 24 * M
    return KR, 144


# ---------------------------------------------------------------- engine
class Engine:
    def __init__(self, P, lam, slots, k, eps=None, c3=None, psi=None, sQ=-1, consts=None):
        """k: lower-index momentum (their conventions); eps (11,11,B), c3 (11,11,11,B), psi (11,32,B) lower vector index."""
        self.P = P
        self.exact = P is EXACT
        md = (lambda x: np.asarray(x, dtype=np.int64)) if self.exact else (lambda x: np.asarray(x, dtype=np.int64) % P)
        self.lam = md(lam)
        self.slots = [md(v) for v in slots]
        self.k = np.array(k, dtype=np.int64)
        self.kP = md(self.k)
        B = next(x.shape[-1] for x in (eps, c3, psi) if x is not None)
        self.B = B
        mp = (lambda x: np.asarray(x, dtype=object)) if self.exact else md       # exact polarisations may be rational
        self.eps = mp(eps) if eps is not None else np.zeros((11, 11, B), dtype=np.int64)
        self.c3 = mp(c3) if c3 is not None else np.zeros((11, 11, 11, B), dtype=np.int64)
        self.psi = mp(psi) if psi is not None else np.zeros((11, 32, B), dtype=np.int64)
        self.sQ = sQ
        from fractions import Fraction
        self.inv = (lambda n: Fraction(1, int(n))) if self.exact else (lambda n: pow(int(n) % P, P - 2, P))
        (KT, dT), (KR, dR) = consts if consts is not None else (build_KT(self.k), build_KR(self.k))
        self.KT = KT.astype(np.int64) % P
        self.KRl = np.einsum('cdtij,j->cdti', KR.astype(np.int64) % P, self.lam) % P
        if self.exact:
            self.KRl = self.KRl.astype(object)
            self.KT = self.KT.astype(object)
        self.iT, self.iR = self.inv(dT), self.inv(dR)
        self.pre = [self._precompute(u) for u in self.slots]
        self.F = {}

    def _precompute(self, u):
        P = self.P
        uC = u.dot(C) % P
        d = {}
        d['t1'] = np.array([uC.dot(G[a]) % P for a in AX])                       # (theta g^a)_beta
        t2L = np.zeros((11, 11, 32), dtype=np.int64)
        for a, b in itertools.combinations(AX, 2):
            v = uC.dot(G[a]).dot(G[b]) % P
            t2L[a, b], t2L[b, a] = v, (-v) % P
        d['t2L'] = t2L                                                             # u^T C G^a G^b  (LL, s_2 = +1)
        d['t2U'] = np.einsum('abi,ij->abj', t2L, C) % P                            # (theta g^ab)^beta = u^T LU
        d['y1'] = d['t1'].dot(self.lam) % P                                        # (theta g^a lambda)
        d['r2'] = t2L.dot(self.lam) % P                                            # u^T C G^a G^b lambda
        d['W'] = np.einsum('i,atij->atj', u, self.KT) % P * self.iT % P            # sum_b k_b theta T_a^{b t} * 24
        d['R'] = np.einsum('i,cdti->cdt', u, self.KRl) % P * self.iR % P
        return d

    def field(self, mask):
        if mask in self.F:
            return self.F[mask]
        P, B = self.P, self.B
        idx = [i for i in range(len(self.slots)) if mask >> i & 1]
        n = len(idx)
        if n == 0:
            f = dict(C3=self.c3.copy(), hL=(-self.eps) % P, hF=(-self.psi) % P,
                     OmL=np.zeros((11, 11, B), dtype=np.int64), hLd=np.zeros((32, B), dtype=np.int64),
                     hLa=np.zeros((11, B), dtype=np.int64), CL=np.zeros((11, 11, B), dtype=np.int64),
                     CaLL=np.zeros((11, B), dtype=np.int64), U=np.zeros(B, dtype=np.int64))
            self._derived(f)
            self.F[mask] = f
            return f
        acc = {key: 0 for key in ('C3', 'hL', 'hF', 'OmL', 'hLd', 'hLa', 'CL', 'CaLL', 'U')}
        for pos, i in enumerate(idx):
            sg = 1 if pos % 2 == 0 else P - 1
            g = self.field(mask & ~(1 << i))
            d = self.pre[i]
            # (4.12) h_a^beta: -(1/n) theta T H  - (1/(4n)) (theta g^bc)^beta Omega_abc
            hF = (-np.einsum('atj,tB->ajB', d['W'], g['Cs']) - self.inv(4) * (np.einsum('bcj,abcB->ajB', d['t2U'], g['Om']) % P)) % P
            # (4.13) h_ab = -(1/n) eta_bb (theta g^b)_beta h_a^beta
            hL = (-np.einsum('bj,ajB->abB', d['t1'], g['hF']) % P * ETA[None, :, None]) % P
            # (4.14) C_abc = (1/n) (Y_abc + Y_bca + Y_cab),  Y_abc = (theta g_ab)_beta h_c^beta
            Y = np.einsum('abj,cjB->abcB', d['t2L'], g['hF']) % P * (S[:, None, None, None] * S[None, :, None, None]) % P
            C3 = (Y + Y.transpose(2, 0, 1, 3) + Y.transpose(1, 2, 0, 3)) % P
            # (4.15) Omega_{lambda cd}: (1/(n+1)) [ R H - (theta g^a lambda) Omega_acd ]
            OmL = (np.einsum('cdt,tB->cdB', d['R'], g['Cs']) - np.einsum('a,acdB->cdB', d['y1'], g['Om'])) % P
            # (4.16) h_lambda^delta: (1/(n+1)) [ 1/4 (theta g^bc)^delta Omega_{lambda bc} - (theta g^a lambda) h_a^delta ]
            hLd = (self.inv(4) * (np.einsum('bcj,bcB->jB', d['t2U'], g['OmL']) % P) - np.einsum('a,ajB->jB', d['y1'], g['hF'])) % P
            # (4.17) h_lambda^a: (1/(n+1)) [ (theta g^a)_delta h_lambda^delta - (theta g^b lambda) h_b^a ],  h_b^a = h_ba eta_aa
            hLa = (np.einsum('aj,jB->aB', d['t1'], g['hLd']) - np.einsum('b,baB->aB', d['y1'], g['hL']) * ETA[:, None]) % P
            # (4.18) C_{lambda ab}
            t1 = np.einsum('bc,acB->abB', (-S[:, None] * d['r2']) % P, g['hL'])            # (theta g_b^c)_lambda h_ac
            twice_antisym = (t1 - t1.transpose(1, 0, 2)) % P                                 # 2 (theta g_[b^c)_lambda h_a]c
            t2 = np.einsum('c,cabB->abB', d['y1'], g['C3'])
            t3 = np.einsum('abj,jB->abB', d['t2L'], g['hLd']) % P * (S[:, None, None] * S[None, :, None]) % P
            CL = (twice_antisym - t2 - t3) % P
            # (4.19) C_{a lambda lambda}: (2/(n+2)) [ (theta g^b lambda) C_{lambda b a} + (theta g_ab)_lambda h_lambda^b ]
            CaLL = (np.einsum('b,baB->aB', d['y1'], g['CL']) +
                    np.einsum('ab,bB->aB', d['r2'] * S[:, None] * S[None, :] % P, g['hLa'])) % P
            # (4.20) U: -(3/(n+3)) (theta g^a lambda) C_{a lambda lambda}
            U = (-np.einsum('a,aB->B', d['y1'], g['CaLL'])) % P
            for key, val in (('C3', C3), ('hL', hL), ('hF', hF), ('OmL', OmL), ('hLd', hLd), ('hLa', hLa),
                             ('CL', CL), ('CaLL', CaLL), ('U', U)):
                acc[key] = (acc[key] + sg * val) % P
        inv = self.inv
        f = dict(C3=acc['C3'] * inv(n) % P, hL=acc['hL'] * inv(n) % P, hF=acc['hF'] * inv(n) % P,
                 OmL=acc['OmL'] * inv(n + 1) % P, hLd=acc['hLd'] * inv(n + 1) % P, hLa=acc['hLa'] * inv(n + 1) % P,
                 CL=acc['CL'] * inv(n + 1) % P, CaLL=acc['CaLL'] * 2 * inv(n + 2) % P, U=acc['U'] * 3 * inv(n + 3) % P)
        self._derived(f)
        self.F[mask] = f
        return f

    def _derived(self, f):
        """Omega_abc (3.25) from h_ab, and C_t on sorted triples, same order."""
        P, k, h = self.P, self.kP, f['hL']
        half = self.inv(2)
        kh = np.einsum('a,bcB->abcB', k, h) % P              # k_a h_bc
        # Om_abc = 1/2 (k_a h_bc - k_b h_ac) - 1/2 (k_a h_cb - k_c h_ab) + 1/2 (k_c h_ba - k_b h_ca)
        # transpose(x,y,z): out[a,b,c] = kh[...]; (1,2,0) -> k_c h_ab, (2,0,1) -> k_b h_ca
        Om = (kh - kh.transpose(1, 0, 2, 3) - kh.transpose(0, 2, 1, 3) + kh.transpose(1, 2, 0, 3)
              + kh.transpose(2, 1, 0, 3) - kh.transpose(2, 0, 1, 3)) % P * half % P
        f['Om'] = Om
        f['Cs'] = np.array([f['C3'][t] for t in TRIPS]) % P   # (165, B)

    # ------------------------------------------------------------ evaluation helpers
    def U(self, slot_ids):
        mask = 0
        for i in slot_ids:
            mask |= 1 << i
        # sign: fields are stored for increasing slot order; reorder sign
        return self.field(mask)['U'] * psign(list(slot_ids)) % self.P

    def m(self, i):
        """sQ/2 k_a (lambda gamma^a u_i)."""
        u = self.slots[i]
        val = sum(int(self.kP[a]) * int(self.lam.dot(C).dot(G[a]).dot(u) % self.P) for a in AX)
        if self.exact:
            return self.sQ * val * self.inv(2)
        return self.sQ * val * self.inv(2) % self.P

    def closure_defect(self, lam_slot, others):
        """(QU)_n on others (n = len(others)): U_{n+1}(lambda, others) + sum_i (-1)^i m(u_i) U_{n-1}(others - i)."""
        P = self.P
        a = self.U([lam_slot] + list(others))
        b = np.zeros(self.B, dtype=np.int64)
        for pos, i in enumerate(others):
            rest = [j for j in others if j != i]
            term = self.m(i) * self.U(rest) % P
            b = (b + (term if pos % 2 == 0 else -term)) % P
        return (a + b) % P, a, b


# ================================================================ replay (C3.2)
import json
import time
from fractions import Fraction


def randpure(rng, nfac=10):
    """Pure spinor: random Spin(11) unipotent image of the smooth point e_0 + c e_7 (exact integers).
    Factors: 1 + c w_i w_j (creation or annihilation pairs, Spin(10)) and 1 + c w_i G^10 (Spin(11)); the latter
    are needed for Zariski density: Spin(10)-only images lie on a hypersurface of the 23-dim cone (tangent rank 22)."""
    v = K.unit(0) + int(rng.integers(1, 4)) * K.unit(7)
    for t in range(nfac):
        kind = 'w10' if t % 4 == 1 else ['cre', 'ann', 'w10'][rng.integers(3)]
        c = int(rng.integers(-9, 10)) if kind != 'w10' or t % 4 != 1 else int(rng.choice([-3, -2, -1, 1, 2, 3]))
        if kind == 'w10':
            U = I32 + c * K.witt(int(rng.integers(10))).dot(G[10])
        else:
            i, j = sorted(rng.choice(5, 2, replace=False))
            off = 0 if kind == 'cre' else 5
            U = I32 + c * K.witt(int(i) + off).dot(K.witt(int(j) + off))
        v = U.dot(v)
    assert all(v.dot(C).dot(G[a]).dot(v) == 0 for a in AX)
    return v


def tangent_rank(lam):
    """rank of span{lam, G^ab lam} (= 23 at a smooth point) and of its Spin(10) part (23 for generic samples)."""
    from flint import fmpz_mat
    v11 = [lam] + [G[a].dot(G[b]).dot(lam) for a, b in itertools.combinations(AX, 2)]
    v10 = [lam] + [G[a].dot(G[b]).dot(lam) for a, b in itertools.combinations(range(10), 2)]
    return fmpz_mat([list(map(int, v)) for v in v11]).rank(), fmpz_mat([list(map(int, v)) for v in v10]).rank()


def to_mod(x, P):
    x = Fraction(x)
    return int(x.numerator) * pow(int(x.denominator), P - 2, P) % P


def line_momenta():
    import physical_gravitino_cut as fx
    p, k = fx.momenta(fx.vector({2: 3, 7: 5}))
    return fx, p, k


def screen_states(kvec, q):
    """A's 128 gamma-traceless, Dirac, transverse gravitino states on a cut line, as integer psi[a, alpha, s]."""
    import A0017_physical_cut as pc
    from math import lcm
    L, _ = pc.physical_screen(kvec, q)
    den = 1
    for i in range(L.nrows()):
        for j in range(L.ncols()):
            den = lcm(den, int(L[i, j].q))
    return np.array([[int(L[i, j] * den) for j in range(128)] for i in range(352)], dtype=np.int64).reshape(11, 32, 128)


def onshell_checks(psi, klow):
    Gs = [g.astype(object) for g in G]
    p = psi.astype(object)
    gt = sum(Gs[a].dot(p[a]) for a in AX)
    ks = sum(int(klow[a]) * Gs[a] for a in AX)
    tr = sum(int(S[a] * klow[a]) * p[a] for a in AX)
    return dict(gamma_traceless=not np.any(gt), dirac=all(not np.any(ks.dot(p[a])) for a in AX), transverse=not np.any(tr))


def kernel_int(rows, ncols):
    from A0016_geometry import kernel
    from math import lcm
    out = []
    for v in kernel(rows, ncols):
        den = 1
        for x in v:
            den = lcm(den, Fraction(x).denominator)
        out.append([int(Fraction(x) * den) for x in v])
    return out


def random_graviton(klow, rng):
    pairs = [(a, b) for a in AX for b in range(a, 11)]
    rows = []
    for b in AX:
        r = [0] * len(pairs)
        for n, (x, y) in enumerate(pairs):
            if y == b:
                r[n] += int(S[x] * klow[x])
            if x == b and x != y:
                r[n] += int(S[y] * klow[y])
        rows.append(r)
    rows.append([int(S[x]) if x == y else 0 for (x, y) in pairs])
    ker = kernel_int(rows, len(pairs))
    c = rng.integers(-3, 4, len(ker))
    v = [sum(int(ci) * kv[n] for ci, kv in zip(c, ker)) for n in range(len(pairs))]
    eps = np.zeros((11, 11, 1), dtype=np.int64)
    for n, (x, y) in enumerate(pairs):
        eps[x, y, 0] = eps[y, x, 0] = v[n]
    return eps, len(ker)


def threeform(pol_or_values):
    c = np.zeros((11, 11, 11, 1), dtype=np.int64)
    for t, val in pol_or_values:
        for perm in itertools.permutations(range(3)):
            c[tuple(t[i] for i in perm) + (0,)] = psign(list(perm)) * val
    return c


def random_threeform(klow, rng):
    rows = []
    for (b, cc) in itertools.combinations(AX, 2):
        r = [0] * 165
        for n, t in enumerate(TRIPS):
            if b in t and cc in t:
                a = [x for x in t if x not in (b, cc)][0]
                r[n] = int(S[a] * klow[a]) * psign([t.index(x) for x in (a, b, cc)])
        rows.append(r)
    ker = kernel_int(rows, 165)
    c = rng.integers(-3, 4, len(ker))
    v = [sum(int(ci) * kv[n] for ci, kv in zip(c, ker)) for n in range(165)]
    return threeform(zip(TRIPS, v)), len(ker)


# ---- printed expansions of 2305.19898 (4.30)-(4.32), evaluated as alternating forms (exact integers / Fractions)
def _alt(nf, term, vs):
    tot = Fraction(0)
    for perm in itertools.permutations(range(nf)):
        tot += psign(list(perm)) * term([vs[i] for i in perm])
    return tot


def printed_U3(lam, vs, eps=None, c3=None):
    lC = lam.dot(C)
    Y = lambda v: np.array([int(lC.dot(G[b]).dot(v)) for b in AX], dtype=object)
    Z = lambda v: np.array([[0 if b1 == b3 else -int(lC.dot(G[b1]).dot(G[b3]).dot(v)) for b3 in AX] for b1 in AX], dtype=object)
    E = ETA.astype(object)

    def term(w):
        t = Fraction(0)
        if eps is not None:
            t += Fraction(-3, 8) * np.einsum('a,b,ac,bc->', E * Y(w[0]), Y(w[1]), Z(w[2]), eps.astype(object))
        if c3 is not None:
            t += Fraction(-1, 8) * np.einsum('a,b,c,abc->', Y(w[0]), Y(w[1]), Y(w[2]), c3.astype(object))
        return t
    return _alt(3, term, vs)


def printed_U4(lam, vs, psi):
    lC = lam.dot(C)
    Y = lambda v: np.array([int(lC.dot(G[b]).dot(v)) for b in AX], dtype=object)
    Z = lambda v: np.array([[0 if b1 == b3 else -int(lC.dot(G[b1]).dot(G[b3]).dot(v)) for b3 in AX] for b1 in AX], dtype=object)
    P1 = lambda v: np.array([[int(v.dot(C).dot(G[b]).dot(psi[c])) for c in AX] for b in AX], dtype=object)       # (v g^b psi_c)
    P2 = lambda v: np.array([[[0 if b1 == b2 else -int(v.dot(C).dot(G[b1]).dot(G[b2]).dot(psi[b3])) for b3 in AX]
                              for b2 in AX] for b1 in AX], dtype=object)                                      # (v g^b1b2 psi_b3)
    E = ETA.astype(object)

    def term(w):
        t1 = np.einsum('a,b,ac,cb->', E * Y(w[0]), Y(w[1]), Z(w[2]) * E[None, :], P1(w[3]))
        t2 = np.einsum('a,b,c,abc->', E * Y(w[0]), E * Y(w[1]), Y(w[2]), P2(w[3]))
        return Fraction(t1, 5) - Fraction(t2, 5)
    return _alt(4, term, vs)


def printed_U5_eps(lam, vs, eps, klow):
    lC = lam.dot(C)
    E = ETA.astype(object)
    Y = lambda v: np.array([int(lC.dot(G[b]).dot(v)) for b in AX], dtype=object)
    Z = lambda v: np.array([[0 if b1 == b3 else -int(lC.dot(G[b1]).dot(G[b3]).dot(v)) for b3 in AX] for b1 in AX], dtype=object)

    def kb(idx, v, w):
        tot = 0
        for a in AX:
            if klow[a]:
                bl = blade(tuple(idx) + (a,))
                if bl is not None:
                    tot += int(klow[a]) * int(v.dot(C).dot(bl).dot(w))
        return tot
    cache = {}

    def B3(i, j):
        if ('3', i, j) not in cache:
            cache[('3', i, j)] = np.array([[-kb((b3, b4), vs[i], vs[j]) for b4 in AX] for b3 in AX], dtype=object)
        return cache[('3', i, j)]

    def B4(i, j):
        if ('4', i, j) not in cache:
            cache[('4', i, j)] = np.array([[[kb((b1, b2, b4), vs[i], vs[j]) for b4 in AX] for b2 in AX] for b1 in AX], dtype=object)
        return cache[('4', i, j)]
    e = eps.astype(object)
    tot = Fraction(0)
    for perm in itertools.permutations(range(5)):
        sg = psign(list(perm))
        w = [vs[i] for i in perm]
        t1 = np.einsum('a,b,ac,cd,bd->', E * Y(w[0]), Y(w[1]), Z(w[2]) * E[None, :], B3(perm[3], perm[4]), e)
        t2 = np.einsum('a,b,c,abd,cd->', E * Y(w[0]), E * Y(w[1]), Y(w[2]), B4(perm[3], perm[4]), e)
        tot += sg * (Fraction(t1, 32) - Fraction(t2, 32))
    return tot


def main(fast=False):
    t0 = time.time()
    rng = np.random.default_rng(20261120)
    out = {}
    fx, p, k = line_momenta()
    q = fx.vector({2: 1, 7: 1})
    klow = S * np.array(k[1], dtype=np.int64)
    # conventions
    out['conventions'] = dict(
        C_antisymmetric=bool((C.T == -C).all()), C_squared_minus_one=bool((C.dot(C) == -I32).all()),
        CG_symmetric=all(bool((C.dot(G[a]).T == C.dot(G[a])).all()) for a in AX),
        their_clifford_with_eta_minus_S=all(bool((C.dot(G[a]).dot(G[b]).dot(C) + C.dot(G[b]).dot(G[a]).dot(C)
                                                  == 2 * ETA[a] * (a == b) * I32).all()) for a in AX for b in AX),
        k_line1_lower=klow.tolist(), k_null=int(sum(S * klow * klow)) == 0, sQ=-1)
    consts = (build_KT(klow), build_KR(klow))
    eps, dim_eps = random_graviton(klow, rng)
    c3, dim_c3 = random_threeform(klow, rng)
    psi128 = screen_states(k[1], q)
    out['line1_states'] = onshell_checks(psi128, klow)
    out['sampler_genericity'] = [tangent_rank(randpure(np.random.default_rng(s))) for s in range(5)]
    out['solution_space_dims'] = dict(graviton=dim_eps, threeform=dim_c3)
    print('setup', round(time.time() - t0, 1), flush=True)
    # (a) printed expansions, exact
    lam = randpure(rng)
    vs = [rng.integers(-4, 5, 32) for _ in range(5)]
    chk = {}
    for name, kw, fn in (('4.30_graviton', dict(eps=eps), lambda: printed_U3(lam, vs[:3], eps=eps[:, :, 0])),
                         ('4.30_threeform', dict(c3=c3), lambda: printed_U3(lam, vs[:3], c3=c3[:, :, :, 0])),
                         ('4.31_gravitino', dict(psi=psi128[:, :, [7]]), lambda: printed_U4(lam, vs[:4], psi128[:, :, 7])),
                         ('4.32_graviton_eps_terms', dict(eps=eps), lambda: printed_U5_eps(lam, vs[:5], eps[:, :, 0], klow))):
        n = {'4.30': 3, '4.31': 4, '4.32': 5}[name[:4]]
        E = Engine(EXACT, lam, vs[:n], klow, sQ=-1, consts=consts, **kw)
        eng = E.U(list(range(n)))[0]
        pr = fn()
        chk[name] = dict(engine=str(eng), printed=str(pr), equal=bool(Fraction(eng) == pr), nonzero=bool(pr != 0))
    out['printed_expansions_exact'] = chk
    print('printed', round(time.time() - t0, 1), flush=True)
    # (b) closure, exact rationals
    lam = randpure(rng)
    slots = [lam] + [rng.integers(-4, 5, 32) for _ in range(5)]
    ex = {}
    for name, kw, nmax in (('graviton', dict(eps=eps), 4), ('threeform', dict(c3=c3), 4),
                           ('gravitino', dict(psi=psi128[:, :, [3]]), 3 if fast else 5)):
        E = Engine(EXACT, lam, slots[:nmax + 1], klow, sQ=-1, consts=consts, **kw)
        rows = []
        for n in range(1, nmax + 1):
            d, a, b = E.closure_defect(0, list(range(1, n + 1)))
            rows.append(dict(n=n, defect=str(d[0]), Q0_part=str(a[0])))
        ex[name] = rows
    out['closure_exact_rationals'] = ex
    print('exact closure', round(time.time() - t0, 1), flush=True)
    # (c) closure mod two primes, mixed batch, to theta^(nmax+1)
    nmax = 7 if fast else 11
    mix = rng.integers(-4, 5, (128, 3))
    psi = np.einsum('ajs,sB->ajB', psi128, mix)
    epsB = eps * (np.arange(3) == 0)[None, None, :]
    c3B = c3 * (np.arange(3) == 1)[None, None, None, :]
    mp = {}
    for P in PRIMES:
        lam = randpure(rng)
        slots = [lam] + [rng.integers(-6, 7, 32) for _ in range(nmax)]
        E = Engine(P, lam, slots, klow, sQ=-1, consts=consts, psi=psi, eps=epsB, c3=c3B)
        rows = []
        for n in range(1, nmax + 1):
            d, a, _ = E.closure_defect(0, list(range(1, n + 1)))
            rows.append(dict(n=n, defect_zero=not np.any(d), Q0_part_nonzero=int(np.count_nonzero(a))))
        mp[str(P)] = rows
        mp['sQ_plus_fails_at_n4'] = None
    # sign of Q_1 is fixed: sQ = +1 fails
    E = Engine(PRIMES[0], lam, slots[:5], klow, sQ=+1, consts=consts, eps=eps)
    mp['sQ_plus_fails_at_n4'] = bool(np.any(E.closure_defect(0, [1, 2, 3, 4])[0]))
    out['closure_mod_p'] = mp
    print('mod p closure', round(time.time() - t0, 1), flush=True)
    # (d) T, R bracket normalisation forced by closure (3-form, n = 4)
    P = PRIMES[0]
    parts = dict(T1=build_KT(klow, (1, 0)), T2=build_KT(klow, (0, 1)), R1=build_KR(klow, (1, 0)), R2=build_KR(klow, (0, 1)))
    zT = (np.zeros_like(parts['T1'][0]), parts['T1'][1])
    zR = (np.zeros_like(parts['R1'][0]), parts['R1'][1])
    rows = []
    for _ in range(6):
        lam = randpure(rng)
        slots = [lam] + [rng.integers(-5, 6, 32) for _ in range(4)]
        defs = []
        for cfg in [(None, None), ('T1', None), ('T2', None), (None, 'R1'), (None, 'R2')]:
            E = Engine(P, lam, slots, klow, sQ=-1, consts=(parts[cfg[0]] if cfg[0] else zT, parts[cfg[1]] if cfg[1] else zR), c3=c3)
            defs.append(int(E.closure_defect(0, [1, 2, 3, 4])[0][0]))
        rows.append([(x - defs[0]) % P for x in defs[1:]] + [(-defs[0]) % P])
    from flint import nmod_mat
    A = nmod_mat(rows, P)
    R_, rk = A.rref()
    sol = [int(R_[i, 4]) for i in range(4)]
    expect = [to_mod(1, P), to_mod(1, P), to_mod(1, P), to_mod(1, P)]
    out['T_R_bracket_fit'] = dict(rank=rk, solution_mod_P=sol, equals_bracket_reading=sol == expect,
                                  meaning='coefficients of (delta g3, g5) in 288*T and (delta delta g2, g6) in 144*R relative to '
                                          'T=(1/36)[delta g3+(1/8)g5], R=(1/6)[delta delta g2+(1/24)g6]; unique solution = 1,1,1,1')
    print('fit', round(time.time() - t0, 1), flush=True)
    # (e) rank of psi -> U_4 on A's 128 line-1 states
    from flint import nmod_mat as NM
    rows = []
    runs = 0
    while True:
        lam = randpure(rng)
        slots = [rng.integers(-6, 7, 32) for _ in range(6)]
        E = Engine(P, lam, slots, klow, sQ=-1, consts=consts, psi=psi128)
        for sub in itertools.combinations(range(6), 4):
            rows.append([int(x) for x in E.U(list(sub))])
        runs += 1
        if len(rows) >= 150:
            break
    out['line1_rank_psi_to_U4'] = dict(samples=len(rows), rank=NM(rows, P).rank(), states=128)
    print('rank', round(time.time() - t0, 1), flush=True)
    # (f) flux externals and the lambda^2 gauge parameter
    fl = []
    for i, (pi, pol) in enumerate(zip(p, fx.POLS)):
        plow = S * np.array(pi, dtype=np.int64)
        c = threeform([(tuple(sorted(pol)), psign([sorted(pol).index(x) for x in pol]))])
        transverse = not np.any(np.einsum('a,abcB->bcB', -S * plow, c))
        cs = (build_KT(plow), build_KR(plow))
        lam = randpure(rng)
        nm = 5 if fast else 7
        slots = [lam] + [rng.integers(-6, 7, 32) for _ in range(nm)]
        E = Engine(P, lam, slots, plow, sQ=-1, consts=cs, c3=c)
        clo = [not np.any(E.closure_defect(0, list(range(1, n + 1)))[0]) for n in range(1, nm + 1)]
        # pure gauge c = p_[a s_bc]: U = U_3 only, and U = Q Lambda with Lambda = (1/4) Y^b Y^c s_bc (exact)
        s = rng.integers(-3, 4, (11, 11))
        s = s - s.T
        cg = np.zeros((11, 11, 11, 1), dtype=object)
        for a, b, cc in itertools.product(AX, repeat=3):
            cg[a, b, cc, 0] = Fraction(int(plow[a] * s[b, cc] + plow[b] * s[cc, a] + plow[cc] * s[a, b]), 3)
        sl = [lam] + [rng.integers(-4, 5, 32) for _ in range(5)]
        Eg = Engine(EXACT, lam, sl, plow, sQ=-1, consts=cs, c3=cg)
        Ug = [Eg.U(list(range(1, n + 1)))[0] for n in range(1, 6)]
        lC = lam.dot(C)
        Yv = lambda v: np.array([int(lC.dot(G[b]).dot(v)) for b in AX], dtype=object)
        Lam = lambda v1, v2: Fraction(int(Yv(v1).dot(s).dot(Yv(v2)) - Yv(v2).dot(s).dot(Yv(v1))), 4)
        m = lambda v: Fraction(-1, 2) * int(sum(int(plow[a]) * int(lC.dot(G[a]).dot(v)) for a in AX))
        v1, v2, v3 = sl[1:4]
        QLam3 = m(v1) * Lam(v2, v3) - m(v2) * Lam(v1, v3) + m(v3) * Lam(v1, v2)
        QLam1 = Lam(lam, sl[1])
        fl.append(dict(external=i, momentum=list(map(int, pi)), pol=list(pol), transverse=transverse, closure_mod_p_n1_to=nm,
                       closure=all(clo), pure_gauge_U_orders_1to5=[str(x) for x in Ug],
                       QLambda_theta1=str(QLam1), QLambda_theta3=str(QLam3), U3_equals_QLambda3=bool(Fraction(Ug[2]) == QLam3)))
        print('flux', i, round(time.time() - t0, 1), flush=True)
    out['flux_externals_and_gauge_parameter'] = fl
    out['runtime_s'] = round(time.time() - t0, 1)
    return out


if __name__ == '__main__':
    import sys
    res = main(fast='--fast' in sys.argv)
    print(json.dumps(res, indent=1))
    json.dump(res, open('C0003-superfields.json', 'w'), indent=1)
