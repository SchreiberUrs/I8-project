"""C5.2(c) (track C): {b, b} for CK's b (1212.5175 eq. 2.30) at order r^1, with the omega of b1 acting on the
lambda-dependence of b0's coefficients (the first composition in which a loop-engine omega differentiates a
coefficient function).  With b0 = V.D (V = 1/2 eta^-1 M_ab k_j G^j G^a G^b lambda) and b1 = A^{XY} D_X D_Y + v.d_lambda
(C0004 normalisation, odd r-linear coefficients):
    {b0, b1} = [ 2 A g V + (v . d_lambda) V ] . D ,   g_YZ = {D_Y, D_Z} = -(C G^e)_YZ k_e .
CK assert {b, b} = 0 (they did not complete the check, 1212.5175 p. 18).  The lambda-derivative is exact (analytic
for V; cross-checked by exact interpolation along lambda + tau v).  Also b0^2 = -1/2 (V C G^e V) k_e = 0.
"""
import os as _os, sys
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import json, itertools, time
import numpy as np
from C0004_bghost import *
import C0004_ckb as CK


def b0_vec_at(lam, Ml, k):
    Ll = bil(lam, lam, 2)
    eta = int(np.sum(Ll * Ml) % P)
    V = np.zeros(32, dtype=np.int64)
    for a, b in itertools.permutations(AX, 2):
        if Ml[a, b] == 0:
            continue
        for j in AX:
            if k[j]:
                V = (V + int(Ml[a, b]) * int(k[j]) % P * (G[j].dot(G[a]).dot(G[b]).dot(lam) % P)) % P
    return V * inv(2) % P, eta


def deriv_interp(lam, w, Ml, k):
    """exact d/dtau of V(lam + tau w) at 0: eta*V is linear*quadratic; use values at tau = 0..4."""
    nums, etas = [], []
    for tau in range(5):
        Vt, et = b0_vec_at((lam + tau * w) % P, Ml, k)
        nums.append(Vt); etas.append(et)
    # V(tau) = N(tau)/eta(tau) with N(tau) = (1/2) M k GGG (lam + tau w) linear; eta quadratic
    N0 = nums[0] % P                            # b0_vec_at returns the numerator N = eta V
    dN = (nums[1] - nums[0]) % P                # N linear in tau
    e0, e1, e2 = etas[0], etas[1], etas[2]
    de = (-3 * e0 + 4 * e1 - e2) * inv(2) % P   # eta quadratic: f'(0) from 0,1,2
    ie = inv(e0)
    return (dN * ie - de * ie % P * ie % P * N0) % P


def check(seed):
    pt = Point(seed)
    V, eta = b0_vec_at(pt.lam, pt.Ml, pt.k)
    V = V * inv(eta) % P
    g = (-pt.CGk) % P
    gV = g.dot(V) % P
    res = {}
    for s in range(3):
        K = c_term(pt, CK.b1_piece, 1, [s])
        A, v = CK.b1_ops(pt, K)
        Asym = (A - A.T) * inv(2) % P            # A antisymmetric part (A^{XY} D_X D_Y)
        AgV = Asym.dot(gV) % P
        dV = deriv_interp(pt.lam, v, pt.Ml, pt.k)
        # analytic derivative: d_v V = 1/2 [eta^-1 M k GGG v - eta^-2 (d_v eta) M k GGG lam]
        Vv, _ = b0_vec_at(v, pt.Ml, pt.k)                 # 1/2 M k GGG v (linear part)
        deta = 2 * int(np.sum(bil(pt.lam, v, 2) * pt.Ml) % P) % P
        Vl, _ = b0_vec_at(pt.lam, pt.Ml, pt.k)
        dV_an = (Vv * inv(eta) - deta * inv(eta) % P * inv(eta) % P * Vl) % P
        tot = (2 * AgV + dV) % P
        nzA, nzd = int(np.count_nonzero(AgV)), int(np.count_nonzero(dV))
        # also test with the opposite relative sign and other ratios: rank of the two vectors
        rk = nmod_mat([[int(x) for x in AgV], [int(x) for x in dV]], P).rank()
        ratio = None
        if rk == 1:
            j = next(i for i in range(32) if AgV[i])
            ratio = rat(int(dV[j]) * inv(int(AgV[j])) % P)
        res[s] = dict(interp_equals_analytic=bool(not np.any((dV - dV_an) % P)), AgV_nonzero=nzA, dV_nonzero=nzd,
                      sum_2AgV_plus_dV_zero=bool(not np.any(tot)), rank_of_pair=rk, ratio_dV_over_AgV=ratio)
    VgV = [int(V.dot(C).dot(G[e]).dot(V) % P) for e in AX]
    return dict(b0_squared_zero=not any(VgV), r1=res)


if __name__ == '__main__':
    out = {s: check(s) for s in (1, 2, 3)}
    out['prime'] = P
    print(json.dumps(out, indent=1))
    json.dump(out, open('C0005-bb.json' if P == 1048573 else 'C0005-bb-p2.json', 'w'), indent=1)


def check_karlsson(seed):
    """same with Karlsson's b1 (1412.5983 4.4a, C0004_bghost solution b1a = -1, b1b = b1c1 = b1c2 = -1/2)."""
    pt = Point(seed)
    N, eta = b0_vec_at(pt.lam, pt.Ml, pt.k)
    V = N * inv(eta) % P
    gV = (-pt.CGk).dot(V) % P
    out = {}
    for s in range(2):
        A = (-1) * c_term(pt, b1a, 1, [s]) % P
        Aa = (A - A.T) * inv(2) % P
        u = sum((-inv(2)) * c_term(pt, f, 1, [s]) for f in (b1b, b1c1, b1c2)) % P
        dV = deriv_interp(pt.lam, u, pt.Ml, pt.k)
        AgV = Aa.dot(gV) % P
        out[s] = dict(rank_of_pair=nmod_mat([[int(x) for x in AgV], [int(x) for x in dV]], P).rank(),
                      sum_zero=bool(not np.any((2 * AgV + dV) % P)), diff_zero=bool(not np.any((2 * AgV - dV) % P)))
    return out


if __name__ == '__main__':
    k = {s: check_karlsson(s) for s in (1, 2)}
    print('Karlsson b1:', k)
    d = json.load(open('C0005-bb.json' if P == 1048573 else 'C0005-bb-p2.json'))
    d['karlsson_b1'] = k
    json.dump(d, open('C0005-bb.json' if P == 1048573 else 'C0005-bb-p2.json', 'w'), indent=1)


# ------------------------------------------------------------------ superfield-level cross-check of {b0, b1} = r W.D
def superfield_check(seed, nbase=4):
    """On an actual on-shell flux external U (A's external 0): X(D_V U) - D_V(X U) = D_W U, where b0 = V.D and
    b1(s) = r (A DD + u.d_lambda) at one r-slot, and W = 2 A_a g V + (u.d)V.  Also reports whether D_W U != 0."""
    from C0005_bcheck import BAction
    ba = BAction(seed, nbase, nr=1)
    st, pt = ba.st, ba.pt
    V = ba.b0_D()
    A, u = ba.b1_ops([0])
    Aa = (A - A.T) * inv(2) % P
    gV = (-pt.CGk).dot(V) % P
    # (u.d)V analytic
    N, eta = b0_vec_at(pt.lam, pt.Ml, pt.k)
    Nu, _ = b0_vec_at(u, pt.Ml, pt.k)
    deta = 2 * int(np.sum(bil(pt.lam, u, 2) * pt.Ml) % P) % P
    ie = inv(eta)
    dV = (Nu * ie - deta * ie % P * ie % P * N) % P
    W = (2 * Aa.dot(gV) + dV) % P
    U = st.U
    DV = lambda T: st.D(V, T, U)
    AD = ba.act_DD(A)                                   # A DD acting on U
    # u.d_lambda U as a function with unit-vector slots available (shifted engines with units)

    def dU_units(T):
        vals = []
        for tau in range(4):
            E = st.E if tau == 0 else ba.engine_at((st.lam + tau * u) % P)
            vals.append(st.U(T, E))
        f0, f1, f2, f3 = vals
        return (-11 * f0 + 18 * f1 - 9 * f2 + 2 * f3) * inv(6) % P

    def ADD_of(F):
        nzr = {}
        for X in range(32):
            if np.any(A[X] % P):
                nzr[X] = A[X] % P

        def G(T):
            out = 0
            for X, row in nzr.items():
                eX = np.zeros(32, dtype=np.int64); eX[X] = 1
                out = (out + st.D(eX, T, lambda T2, r=row: st.D(r, T2, F))) % P
            return out
        return G
    res = []
    subsets = [list(c) for n in (2, 4) for c in itertools.combinations(range(nbase), n)]
    for S in subsets:
        L1 = (ADD_of(DV)(S) + st.D(dV, S, U) + st.D(V, S, dU_units)) % P        # X (D_V U), with u.d acting on V and on U
        L2 = (st.D(V, S, lambda T: (AD(T) + dU_units(T)) % P)) % P             # D_V (X U)
        DW = st.D(W, S, U)
        res.append(dict(S=S, commutator=int((L1 - L2) % P), D_W_U=int(DW), equal=bool((L1 - L2 - DW) % P == 0)))
    return res


if __name__ == '__main__':
    sc = {}
    for seed in (1,):
        sc[seed] = superfield_check(seed)
        print('superfield check', seed, sc[seed], flush=True)
    d = json.load(open('C0005-bb.json' if P == 1048573 else 'C0005-bb-p2.json'))
    d['superfield_check'] = sc
    json.dump(d, open('C0005-bb.json' if P == 1048573 else 'C0005-bb-p2.json', 'w'), indent=1)
