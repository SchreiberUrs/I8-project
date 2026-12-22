"""
seeds_common.py -- three-point superamplitudes (exact) and Lagrangian three-point vertices on the same kinematics.
"""
import random
from onshell3 import *
from pert import *


def susy_structure(D, p=P_DEFAULT):
    """the supersymmetric three-point structures of spinor degree D, exact rational, as dict-vectors"""
    mons, K = invariant_space(D, 0, 0, None, p)
    blocks = []
    for A in range(4):
        for op in (op_Q1, op_Q2):
            M, _ = matrix_of(lambda v, A=A, op=op: op(v, A), mons, p)
            blocks.append((M @ K.T) % p)
    Nn = nullspace_mod(np.vstack(blocks), p)
    W = (Nn @ K) % p
    out = []
    for row in W:
        nz = [int(x) for x in row if x]
        inv = pow(nz[0], p - 2, p)
        vec = {}
        for m, x in zip(mons, row):
            if x:
                q = rat_reconstruct(int(x) * inv % p, p)
                assert q is not None
                vec[m] = q
        assert all(not op(vec, A) for A in range(4) for op in (op_Q1, op_Q2)) and all(not op_stab(vec, g) for g in NIL)
        out.append(vec)
    return out


def component(F, species, zetas):
    """value of the component of F with the given species ('h', 'A', 'p1' = psi^1, 'p2' = psi^2) per leg, on the
       generating spinors zetas[i] = (zeta_0, zeta_1)"""
    total = Fr(0)
    for (legs, gh), v in F.items():
        term = v
        for i, (j, K) in enumerate(legs):
            z0, z1 = zetas[i]
            sp = species[i]
            if sp in ("h", "A"):
                if K not in (1, 2):
                    term = 0; break
                a = 0 if K == 1 else 1
                if sp == "h":
                    term *= z0 ** (3 - j + (1 if a == 0 else 0)) * z1 ** (j + (1 if a == 1 else 0))
                else:
                    if a == 1:
                        term *= Fr(3 - j, 4) * (z0 ** (2 - j) if 3 - j >= 1 else 0) * z1 ** j
                    else:
                        term *= -Fr(j, 4) * z0 ** (3 - j) * (z1 ** (j - 1) if j >= 1 else 0)
            elif sp == "p1":
                if K != 0:
                    term = 0; break
                term *= z0 ** (3 - j) * z1 ** j
            elif sp == "p2":
                if K != 3:
                    term = 0; break
                term *= z0 ** (3 - j) * z1 ** j
            if term == 0:
                break
        total += term
    return total


def waves(zetas, refs):
    """polarization vectors (upper index) eps_i(zeta_i) on the reference three-point kinematics"""
    out = []
    for i in range(3):
        u = [LAM[i][A][0] * zetas[i][0] + LAM[i][A][1] * zetas[i][1] for A in range(4)]
        out.append(polarization(H[i], u, refs[i]))
    return out


KIN = Kin(H)


def vertices(species, eps):
    """formal three-point vertices (derivative -> momentum, no factors of i) of the listed densities, for the given
       bosonic species assignment and polarization vectors"""
    hs = Ser({}); vs = Ser({})
    for i, sp in enumerate(species):
        el = np.array(lower(eps[i]), dtype=object)
        if sp == "h":
            hs = hs + Ser({1 << i: np.multiply.outer(el, el)})
        else:
            vs = vs + Ser({1 << i: el})
    geo = geometry(KIN, hs)
    gup, sq, Riem = geo["gup"], geo["sqrtg"], geo["Riem"]
    out = {}
    def top(s):
        v = s.get(7)
        return Fr(0) if v is None else Fr(v.item()) if hasattr(v, "item") else Fr(v)
    out["EH"] = top(ein(",->", sq, geo["R"]))
    out["Riem2"] = top(ein(",abcd,efgh,ae,bf,cg,dh->", sq, Riem, Riem, gup, gup, gup, gup))
    out["Ric2"] = top(ein(",ab,cd,ac,bd->", sq, geo["Ric"], geo["Ric"], gup, gup))
    if vs.d:
        dv = KIN.d(vs)
        f = dv - ein("ab->ba", dv)
        out["F2"] = top(ein(",ab,cd,ac,bd->", sq, f, f, gup, gup))
        out["CS"] = top(ein("abcde,a,bc,de->", const(EPS), vs, f, f))
        out["CSR"] = top(ein("mnrsl,m,abnr,cdsl,ac,bd->", const(EPS), vs, Riem, Riem, gup, gup))
        out["RFF"] = top(ein(",abcd,ef,gh,ae,bf,cg,dh->", sq, Riem, f, f, gup, gup, gup, gup))
        df = KIN.d(f)                                           # [a,b,c] = d_a f_bc
        Df = df - ein("dab,dc->abc", geo["Gam"], f) - ein("dac,bd->abc", geo["Gam"], f)
        out["DF2"] = top(ein(",abc,def,ad,be,cf->", sq, Df, Df, gup, gup, gup))
        out["RicFF"] = top(ein(",ab,ac,bd,cd->", sq, geo["Ric"], ein("ae,ec->ac", gup, f), ein("be,ed->bd", gup, f), geo["g"]))
        out["RF2"] = top(ein(",,ab,cd,ac,bd->", sq, geo["R"], f, f, gup, gup))
    return out


def random_point(rng):
    zetas = [(rand_fr(rng, -5, 5, 2), rand_fr(rng, -5, 5, 2)) for _ in range(3)]
    refs = []
    for i in range(3):
        while True:
            r = [rand_fr(rng, -4, 4, 2) for _ in range(5)]
            if dot(H[i], r) != 0:
                refs.append(r); break
    return zetas, refs
