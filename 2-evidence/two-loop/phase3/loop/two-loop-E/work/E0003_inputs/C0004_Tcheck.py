"""C4.1c (track C): check of T = 8 eta^-3 (lb g^ab lb)(lb r)(r r) N_ab  (1412.5983 eq. 4.4c; 1212.5175 eq. 2.36) against
(lambda g_ab lambda)[R^a, R^b] = c_T {Q, T}, order by order in r, with R^a fixed in C0003_Roperator (my unit tensors:
R = R0 - R1K + 4/3 K1 - 8/9 K2).  Operator bookkeeping (R's even; L_ab = (lambda g_ab lambda) antisymmetric):
  r^1: identically zero;  r^2: scalar terms (must vanish: T has no r^2);
  r^3: L_ab c2^a N^a(c1^b x^b) . D  =  c_T c_T' (N_ab lambda) . D        ({q, T} part; vector identity);
Checked: proportionality of the r^3 D-vectors (one constant c_T over all components, slots and points).
"""
import os as _os, sys
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import itertools, json, time
import numpy as np
from C0004_bghost import *


def R_parts(pt, lam, slots_c1, slots_c2, V5over=None):
    """c1^b D-vector field V1[b, Z] for slot list (1 slot) and c2^a_{ij} for 2 slots, at the spinor lam (not nec. pure).
    V5over: replace the 5-form bilinear (lam g^(5) lam) inside c2 (for lambda-derivatives)."""
    Ll = bil(lam, lam, 2)
    eta = int(np.sum(Ll * pt.Ml) % P); ie = inv(eta)
    y = formvecs(lam, 3); yl = lowered(y, (0, 1, 2))
    V5 = bil(lam, lam, 5) if V5over is None else V5over
    V5l = lowered(V5, (0, 1, 2, 3, 4))
    Mu = pt.Mu
    Pu = [lowered(p, (0, 1)) for p in pt.Pl]       # back to upper (ETA^2 = 1)
    # R1 = + eta^-2 (M^{ab} P^{cd} - P^{ab} M^{cd}) (l g_bcd D)
    s = slots_c1[0]
    L1u = (np.einsum('ab,cd->abcd', Mu, Pu[s]) - np.einsum('ab,cd->abcd', Pu[s], Mu)) % P
    V1 = ein([('abcd', L1u), ('bcdZ', yl)], 'aZ') * ie % P * ie % P
    # R2 = eta^-3 [ 4/3 K1 - 8/9 K2 ],  K1 = L2^{ab,cd,ef} V_{bcdei} eta_ff N^{if};  K2 = 1/4 sum (...) N^{ij}
    s1, s2 = slots_c2

    def L2u(a, b):
        out = 0
        mats = (Mu, Pu[a], Pu[b])
        for perm in itertools.permutations(range(3)):
            A_, B_, C_ = mats[perm[0]], mats[perm[1]], mats[perm[2]]
            out = (out + SF.psign(list(perm)) * ein([('ab', A_), ('cd', B_), ('ef', C_)], 'abcdef')) % P
        return out
    L2 = (L2u(s1, s2) - L2u(s2, s1)) % P
    K1 = ein([('abcdef', L2), ('bcdei', V5l)], 'aif')                       # coefficient of N^{i f} with eta_ff applied below
    K1 = lowered(K1, (2,))
    K2 = 0
    Ld = lowered(L2, (5,))
    for pos, sg in ((1, 1), (2, -1), (3, 1), (4, -1)):
        letters = 'abcde'
        fl = 'bcde'[pos - 1]
        rest = ''.join(x for x in 'bcde' if x != fl)
        Tdiag = np.einsum('abcde' + fl + '->abcde', Ld) % P
        K2 = (K2 + sg * ein([('abcde', Tdiag), (rest + 'ij', V5l)], 'aij')) % P
    K2 = K2 * inv(4) % P
    c2 = (4 * inv(3) * K1 - 8 * inv(9) * K2) % P * pow(ie, 3, P) % P     # [a, i, j]: coefficient of N^{ij} (upper)
    return V1, c2, eta, Ll


def r3_lhs(pt, s1, s2, s3):
    """L_ab c2^a(s1,s2)_{ij} N^{ij}[V1^b(s3)](lam)  (vector Z)."""
    lam = pt.lam
    V1, c2, eta, Ll = R_parts(pt, lam, [s3], [s1, s2])
    Llow = lowered(Ll, (0, 1))
    # derivative of V1^b(lambda) along w^{ij} = LU(ij)^T lambda: V1 = eta^-2 T(lam), T linear in lam (through y)
    out = np.zeros(32, dtype=np.int64)
    ie = inv(eta)
    Mu = pt.Mu
    Pu = lowered(pt.Pl[s3], (0, 1))
    L1u = (np.einsum('ab,cd->abcd', Mu, Pu) - np.einsum('ab,cd->abcd', Pu, Mu)) % P
    # contract L_ab c2^a_{ij} first -> coefficient C[b, i, j]
    Cb = ein([('ab', Llow), ('aij', c2)], 'bij')
    for i, j in itertools.permutations(AX, 2):
        cc = Cb[:, i, j]
        if not np.any(cc):
            continue
        w = pt.w[i, j]
        # eta' = d/de [(l+ew) g^ab (l+ew)] M_ab = 2 (w g^ab l) M_ab   (bil symmetric for 2-forms)
        Bwl = bil(w, lam, 2)
        detas = 2 * int(np.sum(Bwl * pt.Ml) % P) % P
        yw = lowered(formvecs(w, 3), (0, 1, 2))                         # (w g_bcd)
        yl = lowered(formvecs(lam, 3), (0, 1, 2))
        T = ein([('abcd', L1u), ('bcdZ', yl)], 'aZ'); Tw = ein([('abcd', L1u), ('bcdZ', yw)], 'aZ')
        dV = (-2 * pow(ie, 3, P) * detas % P * T + ie * ie % P * Tw) % P
        out = (out + ein([('b', cc), ('bZ', dV)], 'Z')) % P
    return out


def r3_lhs_alt(pt):
    """alternating 3-form: a(s1,s2) b(s3) - a(s1,s3) b(s2) + a(s2,s3) b(s1)."""
    return (r3_lhs(pt, 0, 1, 2) - r3_lhs(pt, 0, 2, 1) + r3_lhs(pt, 1, 2, 0)) % P


def r3_rhs_alt(pt):
    """{q, T}: c_T (N_ab lambda) . D with c_T = 8 eta^-3 M^{ab} (lb r)(r r): vector 8 eta^-3 (lbr qrr) M^{ab} wl_ab."""
    lb = pt.lb
    ell = [int(lb.dot(C).dot(s)) % P for s in pt.sl]
    q = lambda s, t: 2 * int(pt.sl[s].dot(C).dot(pt.sl[t])) % P
    form = (ell[0] * q(1, 2) - ell[1] * q(0, 2) + ell[2] * q(0, 1)) % P
    vec = ein([('ab', pt.Mu), ('abZ', pt.wl)], 'Z')
    return 8 * pow(pt.ie, 3, P) % P * form % P * vec % P


if __name__ == '__main__' and sys.argv[1:2] != ['r2r4']:
    t0 = time.time()
    ratios = set(); details = []
    for seed in (1, 2, 3):
        pt = Point(seed)
        if not pt.ok:
            continue
        L = r3_lhs_alt(pt); Rr = r3_rhs_alt(pt)
        nz = [i for i in range(32) if Rr[i]]
        rs = set(int(L[i]) * inv(int(Rr[i])) % P for i in nz)
        lz = [i for i in range(32) if L[i] and not Rr[i]]
        details.append(dict(seed=seed, rhs_nonzero=len(nz), lhs_nonzero=int(np.count_nonzero(L)), lhs_outside_rhs_support=len(lz),
                            ratios=[rat(x) for x in rs]))
        ratios |= rs
        print(details[-1], round(time.time() - t0, 1), flush=True)
    out = dict(prime=P, points=details, single_ratio=len(ratios) == 1, ratio=[rat(x) for x in ratios])
    print(out)
    json.dump(out, open('C0004-Tcheck.json' if P == 1048573 else 'C0004-Tcheck-p2.json', 'w'), indent=1)


# ---------------------------------------------------------------- r^2 and r^4 parts
def shuffle_2_2(A, B, slots):
    """alternating 4-form of the product of two even 2-forms A(s,t), B(s,t) (callables)."""
    s = slots
    out = 0
    for i, j in itertools.combinations(range(4), 2):
        rest = [x for x in range(4) if x not in (i, j)]
        sg = SF.psign([i, j] + rest)
        out = (out + sg * A(s[i], s[j]) * B(s[rest[0]], s[rest[1]])) % P if np.isscalar(A(s[i], s[j])) else out
    return out


def r2_check(pt):
    """L_ab R^a R^b at r^2 (scalar, alternating in slots 0,1): -1/2 sum A_ab (C G^e k_e)_ab + L_ab c2^a (N^a r0^b)."""
    lam = pt.lam
    Llow = lowered(pt.Ll, (0, 1))
    V1 = {s: R_parts(pt, lam, [s], [0, 1])[0] for s in (0, 1)}
    c2 = R_parts(pt, lam, [0], [0, 1])[1]                     # alternating in (0,1)
    A = (ein([('ab', Llow), ('aX', V1[0]), ('bY', V1[1])], 'XY') - ein([('ab', Llow), ('aX', V1[1]), ('bY', V1[0])], 'XY')) % P
    A = (-A) % P
    scal1 = (-inv(2) * int(np.sum(A * pt.CGk) % P)) % P
    # N^{ij} r0^b,  r0^b = eta^-1 (M k)^b ;  d_w eta = 2 (w g^cd l) M_cd
    Mk = ein([('bc', pt.Mu), ('c', pt.k)], 'b')
    scal2 = 0
    Cb = ein([('ab', Llow), ('aij', c2)], 'bij')
    for i, j in itertools.permutations(AX, 2):
        if not np.any(Cb[:, i, j]):
            continue
        dEta = 2 * int(np.sum(bil(pt.w[i, j], lam, 2) * pt.Ml) % P) % P
        dr0 = (-pow(pt.ie, 2, P) * dEta % P) * Mk % P
        scal2 = (scal2 + int(Cb[:, i, j].dot(dr0) % P)) % P
    return scal1, scal2, (scal1 + scal2) % P


def c2_at(pt, lam, s1, s2):
    return R_parts(pt, lam, [s1], [s1, s2])[1]


def r4_lhs(pt):
    """L_ab [c2^a (N^a c2^b) N^b + 1/2 c2^a c2^b [N^a, N^b]] as an N-vector, alternating 4-form over slots 0..3."""
    lam = pt.lam
    Llow = lowered(pt.Ll, (0, 1))
    sl = [0, 1, 2, 3]
    c2 = {(i, j): c2_at(pt, lam, i, j) for i, j in itertools.permutations(sl, 2)}
    # derivative of c2^b(s,t) along w^{ij}: c2 = eta^-3 * K(lam) with K quadratic in lam (V5); use exact symmetric difference
    # d/de c2(lam + e w) at e = 0 from values at e = 1, -1, 2, -2 (c2(lam+e w) * eta(e)^3 is a polynomial of degree <= 4 in e)
    def dc2(i, j, s, t):
        """derivative of c2^b(s,t)(lam) along w^{ij}: c2 = eta^-3 K[V5(lam)] -> eta^-3 K[2 (w g5 lam)] - 3 (eta'/eta) c2."""
        w = pt.w[i, j]
        V5p = 2 * bil(w, lam, 5) % P
        part = R_parts(pt, lam, [s], [s, t], V5over=V5p)[1]
        eta1 = 2 * int(np.sum(bil(w, lam, 2) * pt.Ml) % P) % P
        return (part - 3 * eta1 % P * inv(pt.eta) % P * c2[(s, t)]) % P
    total = np.zeros(32, dtype=np.int64)
    for i_, j_ in itertools.combinations(range(4), 2):
        rest = [x for x in range(4) if x not in (i_, j_)]
        sg = SF.psign([i_, j_] + rest)
        A2 = c2[(sl[i_], sl[j_])]            # c2^a (first factor) on slots (i_, j_)
        s, t = sl[rest[0]], sl[rest[1]]
        B2 = c2[(s, t)]                       # c2^b on the remaining slots
        CA = ein([('ab', Llow), ('aij', A2)], 'bij')
        # term 1: sum_{b,ij} CA[b,i,j] * (d_{w^ij} c2^b_{kl})(s,t) * w^{kl}
        t1 = np.zeros(32, dtype=np.int64)
        for i, j in itertools.permutations(AX, 2):
            if not np.any(CA[:, i, j]):
                continue
            d = dc2(i, j, s, t)                                   # [b, k, l]
            t1 = (t1 + ein([('b', CA[:, i, j]), ('bkl', d), ('klZ', pt.w)], 'Z')) % P
        # term 2: 1/2 sum CA[b,ij] B2[b,kl] [N^ij, N^kl],  [N^ij,N^kl] = LU(kl)^T w^ij - LU(ij)^T w^kl
        X = ein([('bij', CA), ('bkl', B2)], 'ijkl')
        t2 = (ein([('ijkl', X), ('klZY', pt.LU2), ('ijY', pt.w)], 'Z') - ein([('ijkl', X), ('ijZY', pt.LU2), ('klY', pt.w)], 'Z')) % P
        total = (total + sg * (t1 + inv(2) * t2)) % P
    return total


def r4_rhs(pt):
    """{s, T}: (s c_T) N_ab with c_T = 8 eta^-3 M^{ab} (lb r)(r r); alternating 4-form over slots 0..3 as an N-vector."""
    lb = pt.lb
    q = lambda s, t: 2 * int(pt.sl[s].dot(C).dot(pt.sl[t])) % P

    def cT3(s0, s1, s2):          # alternating 3-form of (lb r)(r r) on given slots, coefficient tensor M (upper) separately
        ell = lambda s: int(lb.dot(C).dot(pt.sl[s])) % P
        return (ell(s0) * q(s1, s2) - ell(s1) * q(s0, s2) + ell(s2) * q(s0, s1)) % P

    vecM = ein([('ab', pt.Mu), ('abZ', pt.wl)], 'Z')
    total = np.zeros(32, dtype=np.int64)
    for perm in itertools.permutations(range(4)):
        sg = SF.psign(list(perm))
        s0, rest = perm[0], perm[1:]
        # d_{s0} of 8 eta^-3 M^{ab} (lb r)(r r): eta^-3 -> -3 eta^-4 (2 phi_s0);  M -> 2 P(s0);  (lb r) -> (s0 r);  (r r) unchanged
        f1 = (-3) * pow(pt.ie, 4, P) % P * (2 * pt.phi[s0]) % P * cT3(*rest) % P * vecM % P
        vecP = ein([('ab', lowered(pt.Pl[s0], (0, 1))), ('abZ', pt.wl)], 'Z')
        f2 = pow(pt.ie, 3, P) * 2 % P * cT3(*rest) % P * vecP % P
        # (lb r) -> (s0 r): replace ell(s) by (s0 C s)
        ellp = lambda s: int(pt.sl[s0].dot(C).dot(pt.sl[s])) % P
        a, b, c = rest
        cT3p = (ellp(a) * q(b, c) - ellp(b) * q(a, c) + ellp(c) * q(a, b)) % P
        f3 = pow(pt.ie, 3, P) * cT3p % P * vecM % P
        total = (total + sg * 8 * (f1 + f2 + f3)) % P
    # the alternation above sums over all 24 orderings of a 1+3 split; the 3-form cT3 is already alternating: divide by 3!
    return total * inv(6) % P


def higher_orders(seeds=(1, 2)):
    out = []
    for seed in seeds:
        pt = Point(seed, nslots=4)
        if not pt.ok:
            continue
        s1, s2, tot = r2_check(pt)
        L4 = r4_lhs(pt); R4 = r4_rhs(pt)
        nz = [i for i in range(32) if R4[i]]
        rs = set(int(L4[i]) * inv(int(R4[i])) % P for i in nz)
        out.append(dict(seed=seed, r2_R1R1=rat(s1), r2_R2R0=rat(s2), r2_total_zero=tot == 0,
                        r4_ratios=[rat(x) for x in rs], r4_lhs_outside_rhs=int(sum(1 for i in range(32) if L4[i] and not R4[i]))))
        print(out[-1], flush=True)
    return out


if __name__ == '__main__' and sys.argv[1:2] == ['r2r4']:
    # python C0004_Tcheck.py r2r4  -> r^2 and r^4 parts (about 10 min)
    res = higher_orders()
    json.dump(dict(prime=P, points=res), open('C0004-Tcheck-r2r4.json' if P == 1048573 else 'C0004-Tcheck-r2r4-p2.json', 'w'), indent=1)
