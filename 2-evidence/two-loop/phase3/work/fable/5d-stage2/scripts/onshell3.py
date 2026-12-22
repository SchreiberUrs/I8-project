"""
onshell3.py -- three-point on-shell superspace for the five-dimensional minimal supergravity multiplet,
at one fixed kinematic point on the isotropic plane L.  Used by 20_*, 21_*, 30_*.

Three massless momenta h_1 + h_2 + h_3 = 0 in L.  The Lorentz group together with the common rescaling of momenta
acts transitively on such configurations, so a covariant three-point function of homogeneity degree D in the
spinors is the same thing as a vector, at one configuration, in

    V = tensor_i ( Sym^3(z_i) (x) Lambda(eta_i) ) (x) Sym^g(ghosts)

that is annihilated by the stabilizer algebra of the configuration (acting through the little groups).

A function F(lambda, z, eta, epsilon) is assumed to satisfy
   (a) F(lambda_i g_i, g_i^{-1} z_i, g_i^{-1} eta_i) = F          (little group SL(2)_i),
   (b) F(Lambda lambda, z, eta, Lambda epsilon) = F                (Lorentz),
   (c) F(s lambda) = s^D F                                         (homogeneity; D = 2 x momentum degree, a
                                                                    normalized fermion end counting 1/2).
For X in so(5) with X p_i = kappa p_i and X lambda_i = lambda_i (kappa/2 + m_i):
   [ kappa D/2 + sum_i sum_{a,b} m_i[b][a] (z_ia d/dz_ib + eta_ia d/deta_ib) + (X epsilon) d/d epsilon ] F = 0 .
"""
import itertools
from lib5d import *

# ------------------------------------------------------------------ kinematics
H = [[Fr(2), Fr(1), Fr(0), Fr(0), Fr(0)], [Fr(-1), Fr(3), Fr(0), Fr(0), Fr(0)]]
H.append([-(a + b) for a, b in zip(H[0], H[1])])
N = 3


def adapted_spinors(h):
    x, y = h[0], h[1]
    sig = [Fr(1), Fr(0), Fr(0), Fr(0)]
    al = [Fr(0), y, -x, Fr(0)]
    ps = slash(h)
    Nm = [[sum((sig[a] * al[c] - al[a] * sig[c]) * OMEGA[c][b] for c in range(4)) for b in range(4)] for a in range(4)]
    c = next(ps[a][b] / Nm[a][b] for a in range(4) for b in range(4) if Nm[a][b] != 0)
    lam = [[c * sig[A], al[A]] for A in range(4)]
    assert check_spinors(h, lam)
    return lam


LAM = [adapted_spinors(h) for h in H]


def stabilizer(ps, lams):
    """basis of {(X, kappa)}: X in so(5), X p_i = kappa p_i.  Returns list of dicts with V, S, kappa, m (per leg)"""
    ng = len(LORENTZ)
    rows = []
    for p in ps:
        for rho in range(5):
            rows.append([mv(LORENTZ[k][0], p)[rho] for k in range(ng)] + [-p[rho]])
    out = []
    for v in nullspace(rows, ng + 1):
        V = zeros(5, 5); S = zeros(4, 4)
        for k in range(ng):
            if v[k] != 0:
                V = madd(V, LORENTZ[k][0], v[k]); S = madd(S, LORENTZ[k][1], v[k])
        kappa = v[ng]
        ms = []
        for lam in lams:
            Xl = mm(S, lam)
            m = zeros(2, 2)
            for a in range(2):
                rhs = [Xl[A][a] - kappa / 2 * lam[A][a] for A in range(4)]
                sol = solve([[lam[A][0], lam[A][1]] for A in range(4)], rhs)
                assert sol is not None
                m[0][a], m[1][a] = sol[0], sol[1]
            ms.append(m)
        out.append(dict(V=V, S=S, kappa=kappa, m=ms))
    return out


STAB = stabilizer(H[:2], LAM)
# reorganize: one generator with kappa = 1 (the boost) and the rest with kappa = 0
_b = next(g for g in STAB if g["kappa"] != 0)


def _comb(g1, c1, g2, c2):
    return dict(V=madd(smul(c1, g1["V"]), g2["V"], c2), S=madd(smul(c1, g1["S"]), g2["S"], c2),
                kappa=c1 * g1["kappa"] + c2 * g2["kappa"],
                m=[madd(smul(c1, a), b, c2) for a, b in zip(g1["m"], g2["m"])])


BOOST_PLUS = _comb(_b, 1 / _b["kappa"], _b, 0)
NIL = []
for g in STAB:
    if g is _b:
        continue
    NIL.append(_comb(g, 1, BOOST_PLUS, -g["kappa"]))
# the explicit boost B = M_{l1 l1*} + M_{l2 l2*}
_B02 = next(g for g in LORENTZ if g[2] == (0, 2)); _B13 = next(g for g in LORENTZ if g[2] == (1, 3))
BV = madd(_B02[0], _B13[0]); BS = madd(_B02[1], _B13[1])


def boost_data():
    ms = []
    for lam in LAM:
        Xl = mm(BS, lam)
        m = zeros(2, 2)
        for a in range(2):
            rhs = [Xl[A][a] - Fr(1, 2) * lam[A][a] for A in range(4)]
            sol = solve([[lam[A][0], lam[A][1]] for A in range(4)], rhs)
            m[0][a], m[1][a] = sol[0], sol[1]
        ms.append(m)
    return ms


BM = boost_data()
for m in BM:
    assert m[0][1] == 0 and m[1][0] == 0, "boost is not diagonal in the adapted little-group basis"
WZ = [(m[0][0], m[1][1]) for m in BM]                      # little-group weights of z_1, z_2 (and eta_1, eta_2)
WG = [BS[A][A] for A in range(4)]                         # weights of the ghost components
for A in range(4):
    for B_ in range(4):
        assert A == B_ or BS[A][B_] == 0

# ------------------------------------------------------------------ monomials
# key: (legs, ghosts); legs = tuple of (j, K): z_1^{3-j} z_2^j, K bitmask of eta (bit 0: eta_1, bit 1: eta_2)
#                      ghosts = sorted tuple of (k, A) with k in {0,1} for epsilon_1, epsilon_2


def state_weight(i, j, K):
    a1, a2 = WZ[i]
    return a1 * (3 - j) + a2 * j + (a1 if K & 1 else 0) + (a2 if K & 2 else 0)


def eta_count(K):
    return (K & 1) + ((K >> 1) & 1)


def monomials(D, g1=0, g2=0, rcharge=None, n=N):
    """all basis monomials of ghost degree (g1, g2) with boost weight -D/2 (D = total spinor degree, ghosts
       included).  rcharge: if not None, require (#eta) - g1 + g2 == rcharge."""
    out = []
    states = [(j, K) for j in range(4) for K in range(4)]
    gh1 = list(itertools.combinations_with_replacement(range(4), g1))
    gh2 = list(itertools.combinations_with_replacement(range(4), g2))
    for legs in itertools.product(states, repeat=n):
        w = sum(state_weight(i, j, K) for i, (j, K) in enumerate(legs))
        ne = sum(eta_count(K) for _, K in legs)
        if rcharge is not None and ne - g1 + g2 != rcharge:
            continue
        for a in gh1:
            for b in gh2:
                wg = sum(WG[A] for A in a) + sum(WG[A] for A in b)
                if w + wg == -Fr(D, 2):
                    out.append((legs, tuple((0, A) for A in a) + tuple((1, A) for A in b)))
    return out

# ------------------------------------------------------------------ operators on dict-vectors {monomial: coeff}


def _eta_sign(legs, i, a):
    """sign from moving eta_{i a} to its ordered position in the product"""
    s = sum(eta_count(K) for _, K in legs[:i])
    if a == 1 and (legs[i][1] & 1):
        s += 1
    return -1 if s % 2 else 1


def op_eta_mul(vec, i, a, coeff):
    out = {}
    for (legs, gh), v in vec.items():
        j, K = legs[i]
        if K & (1 << a):
            continue
        nl = legs[:i] + ((j, K | (1 << a)),) + legs[i + 1:]
        key = (nl, gh)
        out[key] = out.get(key, 0) + _eta_sign(legs, i, a) * coeff * v
    return out


def op_eta_der(vec, i, a, coeff):
    out = {}
    for (legs, gh), v in vec.items():
        j, K = legs[i]
        if not K & (1 << a):
            continue
        nl = legs[:i] + ((j, K & ~(1 << a)),) + legs[i + 1:]
        key = (nl, gh)
        s = _eta_sign(nl, i, a)
        out[key] = out.get(key, 0) + s * coeff * v
    return out


def op_ghost_mul(vec, k, A, coeff):
    out = {}
    for (legs, gh), v in vec.items():
        key = (legs, tuple(sorted(gh + ((k, A),))))
        out[key] = out.get(key, 0) + coeff * v
    return out


def vadd(a, b, c=1):
    out = dict(a)
    for k, v in b.items():
        nv = out.get(k, 0) + c * v
        if nv == 0:
            out.pop(k, None)
        else:
            out[k] = nv
    return out


def op_little(vec, i, m):
    """sum_{a,b} m[b][a] (z_a d/dz_b + eta_a d/deta_b) on leg i"""
    out = {}
    for (legs, gh), v in vec.items():
        j, K = legs[i]
        # z part: monomial z1^(3-j) z2^j
        terms = []
        if m[0][0] != 0:
            terms.append(((j, K), m[0][0] * (3 - j)))
        if m[1][1] != 0:
            terms.append(((j, K), m[1][1] * j))
        if m[1][0] != 0 and j > 0:                        # z_1 d/dz_2 : coefficient m[b=1][a=0]
            terms.append(((j - 1, K), m[1][0] * j))
        if m[0][1] != 0 and j < 3:                        # z_2 d/dz_1 : coefficient m[b=0][a=1]
            terms.append(((j + 1, K), m[0][1] * (3 - j)))
        for st, c in terms:
            key = (legs[:i] + (st,) + legs[i + 1:], gh)
            out[key] = out.get(key, 0) + c * v
    # eta part
    for a in range(2):
        for b in range(2):
            if m[b][a] != 0:
                tmp = op_eta_der(vec, i, b, 1)
                tmp = op_eta_mul(tmp, i, a, m[b][a])
                out = vadd(out, tmp)
    return {k: v for k, v in out.items() if v != 0}


def op_ghost_rot(vec, S):
    """sum_k sum_{A,B} S[A][B] eps_k^B d/d eps_k^A"""
    out = {}
    for (legs, gh), v in vec.items():
        for pos, (k, A) in enumerate(gh):
            for B_ in range(4):
                if S[A][B_] != 0:
                    ng = tuple(sorted(gh[:pos] + ((k, B_),) + gh[pos + 1:]))
                    key = (legs, ng)
                    out[key] = out.get(key, 0) + S[A][B_] * v
    return {k: v for k, v in out.items() if v != 0}


def op_stab(vec, gen, n=N, lams=None):
    out = {}
    for i in range(n):
        out = vadd(out, op_little(vec, i, gen["m"][i]))
    out = vadd(out, op_ghost_rot(vec, gen["S"]))
    return out


def BRK(A, lam, a):
    """<e_A, lambda^a> = Omega[A][B] lambda[B][a]"""
    return sum(OMEGA[A][B_] * lam[B_][a] for B_ in range(4))


EPS2 = ((0, 1), (-1, 0))          # epsilon_{ab}, epsilon_{12} = +1


def op_Q(vec, n=N, lams=None):
    """Q = sum_i sum_a ( <eps_1 lambda_i^a> eta_ia + <eps_2 lambda_i^a> epsilon_{ab} d/d eta_ib ).
       Q^2 = <eps_1| sum_i pslash_i |eps_2>-type term = 0 by momentum conservation."""
    lams = lams or LAM
    out = {}
    for i in range(n):
        for a in range(2):
            b = 1 - a
            for A in range(4):
                c = BRK(A, lams[i], a)
                if c == 0:
                    continue
                out = vadd(out, op_ghost_mul(op_eta_mul(vec, i, a, c), 0, A, 1))
                out = vadd(out, op_ghost_mul(op_eta_der(vec, i, b, c * EPS2[a][b]), 1, A, 1))
    return out


def op_Q1(vec, A, n=N, lams=None):
    lams = lams or LAM
    out = {}
    for i in range(n):
        for a in range(2):
            c = lams[i][A][a]
            if c != 0:
                out = vadd(out, op_eta_mul(vec, i, a, c))
    return out


def op_Q2(vec, A, n=N, lams=None):
    """Q^2_A = sum_i sum_{a,b} lambda_iA^a epsilon_{ab} d/d eta_ib ;  {Q^1_A, Q^2_B} = - sum_i (l^1 l^2T - l^2 l^1T)_AB = 0"""
    lams = lams or LAM
    out = {}
    for i in range(n):
        for a in range(2):
            b = 1 - a
            c = lams[i][A][a] * EPS2[a][b]
            if c != 0:
                out = vadd(out, op_eta_der(vec, i, b, c))
    return out

# ------------------------------------------------------------------ spaces


def matrix_of(op, basis, p=P_DEFAULT):
    """matrix (mod p) of a linear operator on the span of `basis`; rows are the monomials reached"""
    cols = []
    rowidx = {}
    for b in basis:
        img = op({b: Fr(1)})
        cols.append(img)
        for k in img:
            if k not in rowidx:
                rowidx[k] = len(rowidx)
    M = np.zeros((len(rowidx), len(basis)), dtype=np.int64)
    for c, img in enumerate(cols):
        for k, v in img.items():
            M[rowidx[k], c] = to_mod(v, p)
    return M, rowidx


def invariant_space(D, g1=0, g2=0, rcharge=None, p=P_DEFAULT):
    """stabilizer-invariant vectors: returns (basis monomials, K) with K the kernel basis (rows) mod p"""
    mons = monomials(D, g1, g2, rcharge)
    if not mons:
        return mons, np.zeros((0, 0), dtype=np.int64)
    blocks = []
    for gen in NIL:
        M, _ = matrix_of(lambda v, gen=gen: op_stab(v, gen), mons, p)
        blocks.append(M)
    Mall = np.vstack(blocks) if blocks else np.zeros((0, len(mons)), dtype=np.int64)
    return mons, nullspace_mod(Mall, p)

# ------------------------------------------------------------------ permutations of the legs


def to_gp(vec):
    """dict-vector -> GP in variables ("z", i, a) even, ("h", i, a) odd, ("e", k, A) even"""
    out = GP()
    for (legs, gh), v in vec.items():
        term = GP.const(v)
        for i, (j, K) in enumerate(legs):
            if 3 - j:
                term = term * GP.even(("z", i, 0), 3 - j)
            if j:
                term = term * GP.even(("z", i, 1), j)
        for i, (j, K) in enumerate(legs):
            for a in range(2):
                if K & (1 << a):
                    term = term * GP.odd(("h", i, a))
        for (k, A) in gh:
            term = term * GP.even(("e", k, A))
        out = out + term
    return out


def from_gp(g, n=N):
    vec = {}
    for (ev, od), v in g.d.items():
        ed = dict(ev)
        legs = []
        for i in range(n):
            j = ed.get(("z", i, 1), 0)
            assert ed.get(("z", i, 0), 0) + j == 3
            K = sum(1 << a for a in range(2) if ("h", i, a) in od)
            legs.append((j, K))
        gh = []
        for (name, pw) in ev:
            if name[0] == "e":
                gh += [(name[1], name[2])] * pw
        vec[(tuple(legs), tuple(sorted(gh)))] = v
    return vec


def _spin_lift_GL(g2):
    """the operator Lambda(g^{-T}) on S = Lambda L* in the basis (1, e1, e2, e1^e2), for g acting on L"""
    d = g2[0][0] * g2[1][1] - g2[0][1] * g2[1][0]
    ginvT = [[g2[1][1] / d, -g2[1][0] / d], [-g2[0][1] / d, g2[0][0] / d]]      # (g^{-1})^T
    S = zeros(4, 4)
    S[0][0] = Fr(1)
    for j in range(2):
        for k in range(2):
            S[1 + k][1 + j] = ginvT[k][j]
    S[3][3] = 1 / d
    return S


def perm_action(tau):
    """data for the action of a permutation tau (tuple, tau[i] = image of slot i) on functions at the reference
       configuration:  (tau F)(z, eta) = F( n_i z_{tau(i)}, n_i eta_{tau(i)} )"""
    # g on L with g h_i = h_{tau(i)}
    A = [[H[0][0], H[1][0]], [H[0][1], H[1][1]]]
    Bm = [[H[tau[0]][0], H[tau[1]][0]], [H[tau[0]][1], H[tau[1]][1]]]
    dA = A[0][0] * A[1][1] - A[0][1] * A[1][0]
    Ainv = [[A[1][1] / dA, -A[0][1] / dA], [-A[1][0] / dA, A[0][0] / dA]]
    g2 = mm(Bm, Ainv)
    S = _spin_lift_GL(g2)
    ns = []
    for i in range(N):
        Sl = mm(S, LAM[i])
        n = zeros(2, 2)
        for a in range(2):
            sol = solve([[Sl[Aa][0], Sl[Aa][1]] for Aa in range(4)], [LAM[tau[i]][Aa][a] for Aa in range(4)])
            assert sol is not None
            n[0][a], n[1][a] = sol[0], sol[1]
        ns.append(n)
    return g2, S, ns


def apply_perm(vec, tau):
    """(tau F) for a ghost-free dict-vector"""
    g2, S, ns = perm_action(tau)
    out = GP()
    for (legs, gh), v in vec.items():
        assert not gh
        term = GP.const(v)
        for i, (j, K) in enumerate(legs):
            n = ns[i]
            t = tau[i]
            z = [GP.even(("z", t, 0)) * n[b][0] + GP.even(("z", t, 1)) * n[b][1] for b in range(2)]   # (n z)_b
            for _ in range(3 - j):
                term = term * z[0]
            for _ in range(j):
                term = term * z[1]
        for i, (j, K) in enumerate(legs):
            n = ns[i]
            t = tau[i]
            e = [GP.odd(("h", t, 0)) * n[b][0] + GP.odd(("h", t, 1)) * n[b][1] for b in range(2)]
            for a in range(2):
                if K & (1 << a):
                    term = term * e[a]
        out = out + term
    return from_gp(out)
