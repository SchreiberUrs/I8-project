"""C4.1 (track C): Karlsson's b-ghost (1412.5983 eq. 4.4a), transcribed term by term, checked against {Q, b} = box
order by order in r, in A's Clifford frame with exact modular arithmetic at random generic points.

Each transcribed piece carries a free scalar.  The identity at orders r^0..r^3 is a homogeneous linear system for these
scalars (b0 normalised to 1).  Convention-independent ratios inside each b_p are compared with Karlsson's printed ones;
ratios between different p absorb conventions ({D,D} normalisation, N normalisation, signs).
Q = q + s, q = lambda D (BSG D: {D_a, D_b} = -(C G^e)_ab k_e), s = r d/dlambdabar; N^{ij} = (lambda g^ij w) acts on lambda.
Operator classes and their brackets (derived in NOTE-C-0004-2):
  D d   : {q, c (u.D) d} = -c kappa(u) k-scalar;                 kappa(u) = (lambda C G^e u) k_e
  D D   : {q, c X Y} = c [kappa(x) Y - kappa(y) X]   (c odd)
  N d   : {q, c N d} = c (N lambda . D) k            (c odd)
  D N   : {q, c X N} = c [ -kappa(x) N + X (N lambda . D) ]   (c even)
  {N,N} : {q, c {N1,N2}} = c [ 2 (w1.D) N2 + 2 (w2.D) N1 + (w12 + w21) . D ]   (c odd), w12 = N1 acting on w2(lambda)
  {s, c O} = (s c) O.
"""
import os as _os, sys
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import itertools, json, time
import numpy as np
import C0003_superfields as SF
import C0002_kernels as K
from flint import nmod_mat

G = SF.G; C = SF.C; ETA = SF.ETA; AX = range(11)
P = int(_os.environ.get('P20', '1048573'))
inv = lambda x: pow(int(x) % P, P - 2, P)
LET = 'abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ'


def ein(terms, out):
    """Greedy pairwise einsum with reduction mod P. terms: list of (spec, array)."""
    items = [(s, a % P) for s, a in terms]
    while len(items) > 1:
        best = None
        for i in range(len(items)):
            for j in range(i + 1, len(items)):
                si, sj = items[i][0], items[j][0]
                others = ''.join(items[t][0] for t in range(len(items)) if t not in (i, j)) + out
                keep = ''.join(dict.fromkeys(ch for ch in si + sj if ch in others))
                shared = len(set(si) & set(sj))
                size = np.prod([items[i][1].shape[si.index(ch)] if ch in si else items[j][1].shape[sj.index(ch)] for ch in keep]) if keep else 1
                if best is None or (size, -shared) < (best[0], -best[3]):
                    best = (size, i, j, shared, keep)
        _, i, j, _, keep = best
        r = np.einsum(items[i][0] + ',' + items[j][0] + '->' + keep, items[i][1], items[j][1]) % P
        items = [items[t] for t in range(len(items)) if t not in (i, j)] + [(keep, r)]
    s, a = items[0]
    return np.einsum(s + '->' + out, a) % P if s != out else a


def bil(x, y, k):
    """(x g^{a1..ak} y) upper indices, spinor-product convention of C0003 (even k: -x^T C G y; odd: +x^T LL y)."""
    out = np.zeros((11,) * k, dtype=np.int64)
    for idx in itertools.combinations(AX, k):
        if k % 2 == 0:
            v = -int(x.dot(C).dot(SF.blade(idx)).dot(y))
        else:
            v = int(x.dot(SF.LL(idx)).dot(y))
        for p in itertools.permutations(range(k)):
            out[tuple(idx[q] for q in p)] = SF.psign(list(p)) * v
    return out % P


def formvecs(lam, k):
    out = np.zeros((11,) * k + (32,), dtype=np.int64)
    for idx in itertools.combinations(AX, k):
        v = SF.LU(idx).T.dot(lam) % P
        for p in itertools.permutations(range(k)):
            out[tuple(idx[q] for q in p)] = SF.psign(list(p)) * v % P
    return out


def lowered(T, axes):
    for ax in axes:
        sh = [1] * T.ndim; sh[ax] = 11
        T = T * ETA.reshape(sh)
    return T % P


class Point:
    def __init__(self, seed, nslots=3):
        rng = np.random.default_rng(seed)
        self.lam = lam = SF.randpure(rng)
        self.lb = lb = SF.randpure(rng)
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
        self.phi = [int(np.sum(self.Ll * p) % P) for p in self.Pl]       # (lb g_ab r)(l g^ab l)
        self.V5 = bil(lam, lam, 5)
        self.x = formvecs(lam, 1); self.y = formvecs(lam, 3); self.w = formvecs(lam, 2)
        self.wl = lowered(self.w, (0, 1))
        self.LU2 = np.array([[SF.LU((i, j)).T % P if i != j else np.zeros((32, 32), dtype=np.int64) for j in AX] for i in AX])
        lC = lam.dot(C) % P
        self.ke = sum(int(self.k[e]) * (lC.dot(G[e]) % P) for e in AX) % P
        self.kup = (ETA * self.k) % P
        self.lbr = [int(lb.dot(C).dot(s)) % P for s in self.sl]          # (lbar r) = lbar^T C r
        self.CGk = sum(int(self.k[e]) * (C.dot(G[e]) % P) for e in AX) % P


# ---------------------------------------------------------------- L tensors as alternating forms in r-slots
def Lp(pt, mats):
    """L^(p) for the pair objects mats = [M or 2P_s or B..., P(t1), ..., P(tp)] (lower): antisymmetrisation over the p+1
    pair positions with sign (no weight).  Returns a (11,)*(2p+2) array."""
    n = len(mats)
    letters = [LET[2 * i:2 * i + 2] for i in range(n)]
    out = 0
    for perm in itertools.permutations(range(n)):
        spec = [letters[perm[i]] for i in range(n)]       # object i goes to position perm[i]
        arr = ein([(spec[i], mats[i]) for i in range(n)], ''.join(letters))
        out = (out + SF.psign(list(perm)) * arr) % P
    return out


def alt_slots(fn, slots):
    """sum over permutations of the slot list with sign: fn(ordered slots)."""
    out = 0
    for perm in itertools.permutations(range(len(slots))):
        out = (out + SF.psign(list(perm)) * fn([slots[i] for i in perm])) % P
    return out


def coeff_L(pt, p, slots):
    """eta^-(p+1) L^(p)(slots) (alternating; with one P per slot)."""
    e = pow(pt.ie, p + 1, P)
    return alt_slots(lambda sl: Lp(pt, [pt.Ml] + [pt.Pl[s] for s in sl]), slots) * e % P


def Lsum(pt, piece, mats):
    """antisymmetrisation over pair positions: object i placed at position perm[i]."""
    n = len(mats)
    out = 0
    for perm in itertools.permutations(range(n)):
        pos = [None] * n
        for i in range(n):
            pos[perm[i]] = mats[i]
        out = (out + SF.psign(list(perm)) * piece(pt, pos)) % P
    return out


def c_term(pt, piece, p, slots):
    """alternating form of eta^-(p+1) [L^(p) . piece] on the p slots."""
    e = pow(pt.ie, p + 1, P)
    return alt_slots(lambda sl: Lsum(pt, piece, [pt.Ml] + [pt.Pl[t] for t in sl]), slots) * e % P


def s_term(pt, piece, p, slots):
    """alternating form of (s c) for c = eta^-(p+1) L^(p) . piece, on p+1 slots."""
    e = pow(pt.ie, p + 1, P); e2 = pow(pt.ie, p + 2, P)

    def f(sl):
        s0, rest = sl[0], sl[1:]
        base = [pt.Ml] + [pt.Pl[t] for t in rest]
        val = (-(p + 1)) * e2 % P * (2 * pt.phi[s0]) % P * Lsum(pt, piece, base) % P
        d = Lsum(pt, piece, [2 * pt.Pl[s0] % P] + base[1:])
        for i, t in enumerate(rest):
            mats = list(base); mats[1 + i] = pt.Bl[(s0, t)]
            d = (d + Lsum(pt, piece, mats)) % P
        return (val + e * d) % P
    return alt_slots(f, slots)


# ---------------------------------------------------------------- Karlsson's pieces (printed weights included)
def b1a(pt, m):     # L_{ab,cd} (l g^a D)(l g^bcd D)  -> two-D matrix [X,Y]
    return ein([('ab', m[0]), ('cd', m[1]), ('aX', pt.x), ('bcdY', pt.y)], 'XY')


def b1b(pt, m):     # 2 L_{ab,cd} (l g^abc_ij l) N^di d^j  -> N-vector
    V = lowered(pt.V5, (3,))
    return 2 * ein([('ab', m[0]), ('cd', m[1]), ('abcij', V), ('diZ', pt.w), ('j', pt.k)], 'Z') % P


def b1c1(pt, m):    # 2/3 L_{ab,cd} (l g^abcij l) N_ij d^d
    return 2 * inv(3) * ein([('ab', m[0]), ('cd', m[1]), ('abcij', pt.V5), ('ijZ', pt.wl), ('d', pt.kup)], 'Z') % P


def b1c2(pt, m):    # -2/3 L_{ab,cd} eta^bd (l g^apcij l) N_ij d_p
    return (-2) * inv(3) * ein([('ab', lowered(m[0], (1,))), ('cb', m[1]), ('apcij', pt.V5), ('ijZ', pt.wl), ('p', pt.k)], 'Z') % P


def b2a(pt, m):     # -1/3 L_{ab,cd,ef} (l g^abcij l)(l g^def D) N_ij  -> D.N matrix [X(D), Z(N)]
    return (-1) * inv(3) * ein([('ab', m[0]), ('cd', m[1]), ('ef', m[2]), ('abcij', pt.V5), ('defX', pt.y), ('ijZ', pt.wl)], 'XZ') % P


def b2b(pt, m):     # +4 L (l g^abcei l) eta^fj (l g^d D) N_ij
    return 4 * ein([('ab', m[0]), ('cd', m[1]), ('ef', m[2]), ('abcei', pt.V5), ('dX', pt.x), ('ifZ', lowered(pt.w, (0,)))], 'XZ') % P


def b2c(pt, m):     # -8/3 L eta^{f[a} (l g^{bce]ij} l) (l g^d D) N_ij
    tot = 0
    for sg, fl, rest in ((1, 'a', 'bce'), (-1, 'b', 'ace'), (1, 'c', 'abe'), (-1, 'e', 'abc')):
        spec_ef = 'e' + fl if fl != 'e' else 'ee'
        if fl == 'e':
            continue                                   # eta^{fe} with f,e in the same pair: L antisymmetric -> 0
        tot = (tot + sg * ein([('ab', m[0]), ('cd', m[1]), (spec_ef, lowered(m[2], (1,))), (rest + 'ij', pt.V5),
                                ('dX', pt.x), ('ijZ', pt.wl)], 'XZ')) % P
    return (-8) * inv(3) * inv(4) * tot % P


def b3_coeffs(pt, m, which):
    """coefficient tensor C[i,j,k,l] (N_ij, N_kl both lower) for 4/3 L(4 pairs) V5^{abcij} [V5^{defgk} eta^{hl} | -2/3 eta^{h[d} V5^{efg]kl}]."""
    mats = [('ab', m[0]), ('cd', m[1]), ('ef', m[2]), ('gh', m[3]), ('abcij', pt.V5)]
    if which == 'a':
        Ck = ein(mats + [('defgk', pt.V5)], 'ijkh')            # h free (upper after eta^{hl}: N_k^h)
        return 4 * inv(3) * lowered(Ck, (3,)) % P                 # -> N_{k l} with l lowered
    tot = 0
    for sg, hl, rest in ((1, 'd', 'efg'), (-1, 'e', 'dfg'), (1, 'f', 'deg'), (-1, 'g', 'def')):
        mm_ = list(mats)
        # eta^{h x}: identify h with x in the 4th pair (index h of 'gh') unless x is g (same pair -> 0)
        if hl == 'g':
            continue
        mm_[3] = ('g' + hl, lowered(m[3], (1,)))
        tot = (tot + sg * ein(mm_ + [(rest + 'kl', pt.V5)], 'ijkl')) % P
    return 4 * inv(3) * (-2) * inv(3) * inv(4) * tot % P


def b3_ops(pt, Cijkl):
    """{N_ij, N_kl} with coefficient C: returns (S[Y,Z] = sum C w_ij (x) w_kl, first-order vector sum C (w12 + w21))."""
    S = ein([('ijkl', Cijkl), ('ijY', pt.wl), ('klZ', pt.wl)], 'YZ')
    LUl = lowered(pt.LU2, (0, 1))
    v1 = ein([('ijkl', Cijkl), ('klZY', LUl), ('ijY', pt.wl)], 'Z')     # N_ij acting on w_kl(lambda)
    v2 = ein([('ijkl', Cijkl), ('ijZY', LUl), ('klY', pt.wl)], 'Z')
    return S, (v1 + v2) % P


def b0_s(pt, slot):
    i = pt.ie; d = 2 * pt.phi[slot] % P
    sM = (-i * i % P * d % P * pt.Ml + 2 * i * pt.Pl[slot]) % P
    V = np.zeros(32, dtype=np.int64)
    for a, b in itertools.permutations(AX, 2):
        if sM[a, b] == 0:
            continue
        for j in AX:
            if pt.k[j] == 0:
                continue
            u = G[j].dot(G[a]).dot(G[b]).dot(pt.lam) % P
            V = (V + int(sM[a, b]) * int(pt.k[j]) % P * u) % P
    return V * inv(2) % P


NAMES = ['b0', 'b1a', 'b1b', 'b1c1', 'b1c2', 'b2a', 'b2b', 'b2c', 'b3a', 'b3b']


def rows_at(pt, orders=(1, 2, 3)):
    rows = []
    ke = pt.ke
    if 1 in orders:
        cols = {n: np.zeros(32, dtype=np.int64) for n in NAMES}
        cols['b0'] = b0_s(pt, 0)
        A = c_term(pt, b1a, 1, [0]); cols['b1a'] = (A.T.dot(ke) - A.dot(ke)) % P
        for n, f in (('b1b', b1b), ('b1c1', b1c1), ('b1c2', b1c2)):
            cols[n] = c_term(pt, f, 1, [0])
        for x in range(32):
            rows.append(('r1', [int(cols[n][x]) for n in NAMES]))
    if 2 in orders:
        mats = {n: np.zeros((32, 32), dtype=np.int64) for n in NAMES}
        nvs = {n: np.zeros(32, dtype=np.int64) for n in NAMES}
        mats['b1a'] = s_term(pt, b1a, 1, [0, 1])
        for n, f in (('b1b', b1b), ('b1c1', b1c1), ('b1c2', b1c2)):
            nvs[n] = s_term(pt, f, 1, [0, 1])
        for n, f in (('b2a', b2a), ('b2b', b2b), ('b2c', b2c)):
            R = c_term(pt, f, 2, [0, 1])
            mats[n] = R; nvs[n] = (-ke.dot(R)) % P
        for (a, b) in zip(*np.triu_indices(32, 1)):
            rows.append(('r2A', [int((mats[n][a, b] - mats[n][b, a]) % P) for n in NAMES]))
        rows.append(('r2s', [int(np.sum(((mats[n] + mats[n].T) % P) * pt.CGk) % P) for n in NAMES]))
        for x in range(32):
            rows.append(('r2N', [int(nvs[n][x]) for n in NAMES]))
    if 3 in orders:
        DN = {n: np.zeros((32, 32), dtype=np.int64) for n in NAMES}
        DV = {n: np.zeros(32, dtype=np.int64) for n in NAMES}
        for n, f in (('b2a', b2a), ('b2b', b2b), ('b2c', b2c)):
            DN[n] = s_term(pt, f, 2, [0, 1, 2])
        for n, which in (('b3a', 'a'), ('b3b', 'b')):
            Cc = c_term(pt, lambda q, m, w=which: b3_coeffs(q, m, w), 3, [0, 1, 2])
            S, v = b3_ops(pt, Cc)
            DN[n] = 2 * (S + S.T) % P; DV[n] = v
        for a in range(32):
            for b in range(32):
                rows.append(('r3DN', [int(DN[n][a, b]) for n in NAMES]))
        for x in range(32):
            rows.append(('r3D', [int(DV[n][x]) for n in NAMES]))
    return rows


def rat(x, bound=3000):
    x %= P
    for d in range(1, bound):
        u = x * d % P
        if u < bound:
            return '%d/%d' % (u, d) if d > 1 else str(u)
        if P - u < bound:
            return '-%d/%d' % (P - u, d) if d > 1 else '-%d' % (P - u)
    return '?'


def solve(rows):
    A = nmod_mat([r for _, r in rows if any(r)], P)
    R, rk = A.rref()
    piv = []
    for i in range(rk):
        for j in range(len(NAMES)):
            if int(R[i, j]):
                piv.append(j); break
    free = [j for j in range(len(NAMES)) if j not in piv]
    sols = []
    for f in free:
        v = [0] * len(NAMES); v[f] = 1
        for i, pj in enumerate(piv):
            v[pj] = (-int(R[i, f])) % P
        sols.append(v)
    return rk, piv, sols


if __name__ == '__main__':
    t0 = time.time()
    res = {}
    for orders in ((1, 2), (1, 2, 3)):
        rows = []
        for seed in (1, 2, 3, 4):
            pt = Point(seed)
            if not pt.ok:
                continue
            rows += rows_at(pt, orders)
        rk, piv, sols = solve(rows)
        sol_list = []
        for v in sols:
            nz = [j for j in range(len(NAMES)) if v[j]]
            ref = v[0] if v[0] else v[nz[0]]
            sol_list.append({NAMES[j]: rat(v[j] * inv(ref)) for j in nz})
        res['orders_' + ''.join(map(str, orders))] = dict(rows=len(rows), rank=rk, pivots=[NAMES[j] for j in piv], null_space=sol_list)
        print(orders, rk, sol_list, round(time.time() - t0, 1), flush=True)
    res['prime'] = P
    res['reading'] = ('b0..b2 of 1412.5983 eq. 4.4a: unique solution at r^1, r^2 with printed internal ratios '
                      '(b1b:b1c1:b1c2 = 1:1:1 and b2a:b2b:b2c = 1:1:1 after the printed weights); b3 as printed: no solution at r^3')
    json.dump(res, open('C0004-bghost.json' if P == 1048573 else 'C0004-bghost-p2.json', 'w'), indent=1)
