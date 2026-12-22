"""
08_free_module_check.py -- the algebra behind "rigid off-shell supersymmetry has no anomaly of its own",
checked by exact linear algebra in the smallest example with the same structure as 3D N=1 (two real
supercharges):  one unconstrained real superfield  Phi = phi + theta_a psi_a + theta_1 theta_2 F  in one
dimension (t), with

      Q_a phi = psi_a ,   Q_a psi_b = delta_ab phi' + eps_ab F ,   Q_a F = eps_ab psi_b' ,
      {Q_a, Q_b} = 2 delta_ab d/dt .

On local functionals (polynomials in the fields and their derivatives modulo total derivatives) the Q_a
anticommute, so they generate an exterior algebra Lambda[Q_1,Q_2].  A breaking of the Ward identity is
Delta = xi^a Delta_a (xi commuting constants); Wess-Zumino consistency is Q_a Delta_b + Q_b Delta_a = 0 and
"removable" means Delta_a = Q_a B.   The script computes, for field number n and weight w,

      dim H^1  =  dim{consistent Delta} - dim{removable Delta}

 (A) for off-shell functionals: expected 0 for all n >= 1 (free-module statement of REPORT section 5.2);
 (B) for the same multiplet restricted to the stationary surface of the free action
     (F = 0, phi'' = 0, psi' = 0), where the algebra closes only on shell.  This is the complex that computes
     the BV cohomology in non-negative ghost number.  It is NOT acyclic: e.g. Delta_a = eps_ab psi_b.

Weights (doubled, to stay integral): phi^(k): 2k, psi^(k): 2k+1, F^(k): 2k+2;  d/dt: +2,  Q: +1.
All arithmetic is exact (rational).
"""
from fractions import Fraction
from itertools import combinations_with_replacement, combinations
import sympy as sp
from sympy.polys.matrices import DomainMatrix
from sympy import QQ

EPS = {(1, 2): 1, (2, 1): -1, (1, 1): 0, (2, 2): 0}


# a monomial is (bos, fer): bos = sorted tuple of bosonic generators, fer = strictly increasing tuple of
# fermionic generators.  generators: ('phi',k), ('F',k) bosonic;  ('psi',a,k) fermionic.
def wt(g):
    if g[0] == 'phi':
        return 2 * g[1]
    if g[0] == 'F':
        return 2 * g[1] + 2
    return 2 * g[2] + 1


def add(dct, key, c):
    if c == 0:
        return
    dct[key] = dct.get(key, 0) + c
    if dct[key] == 0:
        del dct[key]


def insert_fermion(fer, g, pos_sign=1):
    """multiply  g * (fer string)  with g fermionic placed at the FRONT; returns (sign, new tuple) or None."""
    if g in fer:
        return None
    lst = list(fer)
    idx = sum(1 for h in lst if h < g)
    lst.insert(idx, g)
    return ((-1) ** idx) * pos_sign, tuple(lst)


class Model:
    def __init__(self, onshell):
        self.onshell = onshell

    def allowed(self, g):
        if not self.onshell:
            return True
        if g[0] == 'F':
            return False
        if g[0] == 'phi':
            return g[1] <= 1
        return g[2] == 0

    # action of derivations on generators: list of (coeff, generator)
    def d_gen(self, g):
        if g[0] == 'psi':
            h = ('psi', g[1], g[2] + 1)
        else:
            h = (g[0], g[1] + 1)
        return [(1, h)] if self.allowed(h) else []

    def q_gen(self, a, g):
        out = []
        if g[0] == 'phi':
            out = [(1, ('psi', a, g[1]))]
        elif g[0] == 'F':
            out = [(EPS[(a, b)], ('psi', b, g[1] + 1)) for b in (1, 2) if EPS[(a, b)]]
        else:
            b, k = g[1], g[2]
            if a == b:
                out.append((1, ('phi', k + 1)))
            if EPS[(a, b)]:
                out.append((EPS[(a, b)], ('F', k)))
        return [(c, h) for c, h in out if self.allowed(h)]

    def apply(self, vec, kind, a=None):
        """apply d/dt (kind='d') or Q_a (kind='q') to a vector {monomial: coeff}."""
        res = {}
        for (bos, fer), c in vec.items():
            # act on bosonic factors
            for i, g in enumerate(bos):
                if i > 0 and bos[i - 1] == g:
                    continue                      # handle multiplicity via count
                mult = bos.count(g)
                rest = list(bos); rest.remove(g)
                img = self.d_gen(g) if kind == 'd' else self.q_gen(a, g)
                for cc, h in img:
                    if kind == 'd':
                        add(res, (tuple(sorted(rest + [h])), fer), c * mult * cc)
                    else:                           # Q(boson) is a fermion, standing to the left of fer
                        ins = insert_fermion(fer, h)
                        if ins:
                            add(res, (tuple(rest), ins[1]), c * mult * cc * ins[0])
            # act on fermionic factors
            for i, g in enumerate(fer):
                rest = fer[:i] + fer[i + 1:]
                img = self.d_gen(g) if kind == 'd' else self.q_gen(a, g)
                for cc, h in img:
                    if kind == 'd':                 # even derivation: replace in place
                        ins = insert_fermion(rest, h)
                        if ins:
                            # sign: h sits at position i, moving it to the front costs (-1)^i
                            add(res, (bos, ins[1]), c * cc * ins[0] * (-1) ** i)
                    else:                           # odd derivation passes i fermions; image is bosonic
                        add(res, (tuple(sorted(list(bos) + [h])), rest), c * cc * (-1) ** i)
        return res

    def monomials(self, n, w):
        """all monomials with n fields and doubled weight w."""
        kmax = w // 2 + 1
        bosg = [g for g in [('phi', k) for k in range(kmax + 1)] + [('F', k) for k in range(kmax + 1)]
                if self.allowed(g) and wt(g) <= w]
        ferg = [g for g in [('psi', a, k) for a in (1, 2) for k in range(kmax + 1)] if self.allowed(g) and wt(g) <= w]
        out = []
        for nf in range(0, n + 1):
            for fer in combinations(sorted(ferg), nf):
                wf = sum(wt(g) for g in fer)
                if wf > w:
                    continue
                for bos in combinations_with_replacement(sorted(bosg), n - nf):
                    if wf + sum(wt(g) for g in bos) == w:
                        out.append((tuple(bos), tuple(fer)))
        return out


def rank(rows, ncols):
    if not rows or ncols == 0:
        return 0
    M = DomainMatrix([[QQ(int(x.numerator), int(x.denominator)) if isinstance(x, Fraction) else QQ(x) for x in r] for r in rows],
                     (len(rows), ncols), QQ)
    return M.rank()


def H1(model, n, w):
    """dim H^1 with Delta_a of doubled weight w+1 (so B has weight w)."""
    P = {u: model.monomials(n, u) for u in (w - 2, w - 1, w, w + 1, w + 2)}
    idx = {u: {m: i for i, m in enumerate(P[u])} for u in P}

    def mat(src, dst, kind, a=None):
        rows = []
        for m in P[src]:
            img = model.apply({m: Fraction(1)}, kind, a)
            row = [Fraction(0)] * len(P[dst])
            for mm, c in img.items():
                row[idx[dst][mm]] = c
            rows.append(row)
        return rows                                   # rows = images of basis vectors

    n1, n2 = len(P[w + 1]), len(P[w + 2])
    # d1: (D1, D2) in P(w+1)^2 -> (Q1 D1, Q1 D2 + Q2 D1, Q2 D2) in P(w+2)^3
    Q1 = mat(w + 1, w + 2, 'q', 1); Q2 = mat(w + 1, w + 2, 'q', 2)
    z = [Fraction(0)] * n2
    d1 = [Q1[i] + Q2[i] + z for i in range(n1)] + [z + Q1[i] + Q2[i] for i in range(n1)]
    dd = mat(w, w + 2, 'd')                           # total derivatives in P(w+2)
    dblock = [r + z + z for r in dd] + [z + r + z for r in dd] + [z + z + r for r in dd]
    r1 = rank(d1 + dblock, 3 * n2) - rank(dblock, 3 * n2)
    dlow = mat(w - 1, w + 1, 'd')                     # total derivatives in P(w+1)
    rd = rank(dlow, n1)
    dimZ = 2 * n1 - r1 - 2 * rd
    # d0: B in P(w) -> (Q1 B, Q2 B) in P(w+1)^2, modulo total derivatives
    q1 = mat(w, w + 1, 'q', 1); q2 = mat(w, w + 1, 'q', 2)
    zz = [Fraction(0)] * n1
    d0 = [q1[i] + q2[i] for i in range(len(P[w]))]
    dblk = [r + zz for r in dlow] + [zz + r for r in dlow]
    r0 = rank(d0 + dblk, 2 * n1) - rank(dblk, 2 * n1)
    return dimZ - r0, dimZ, r0


def selftest(model):
    """{Q_a,Q_b} = 2 delta_ab d/dt on a few monomials."""
    ok = True
    for n, w in ((1, 3), (2, 4), (2, 5), (3, 4)):
        for m in model.monomials(n, w):
            v = {m: Fraction(1)}
            for a in (1, 2):
                for b in (1, 2):
                    lhs = {}
                    for k_, c in model.apply(model.apply(v, 'q', b), 'q', a).items():
                        add(lhs, k_, c)
                    for k_, c in model.apply(model.apply(v, 'q', a), 'q', b).items():
                        add(lhs, k_, c)
                    for k_, c in model.apply(v, 'd').items():
                        add(lhs, k_, -2 * c * (1 if a == b else 0))
                    ok = ok and not lhs
    return ok


if __name__ == "__main__":
    off = Model(onshell=False)
    on = Model(onshell=True)
    print("algebra {Q_a,Q_b} = 2 delta_ab d/dt :  off-shell", "PASS" if selftest(off) else "FAIL",
          "| on the stationary surface", "PASS" if selftest(on) else "FAIL")
    print("\n(A) off-shell functionals:  dim H^1 (consistent, removable) for field number n and weight w/2 of B")
    allzero = True
    for n, wmax in ((1, 6), (2, 6), (3, 4), (4, 3)):
        line = []
        for w in range(0, wmax + 1):
            h, zdim, bdim = H1(off, n, w)
            allzero = allzero and h == 0
            line.append("w=%s: %d (%d,%d)" % (Fraction(w, 2), h, zdim, bdim))
        print("   n=%d  " % n + "   ".join(line))
    print("   -> H^1 = 0 in every case:", "PASS" if allzero else "FAIL")
    print("\n(B) the same multiplet on the stationary surface (F = 0, phi'' = 0, psi' = 0): dim H^1")
    nonzero = False
    for n, wmax in ((1, 4), (2, 5), (3, 4)):
        line = []
        for w in range(0, wmax + 1):
            h, zdim, bdim = H1(on, n, w)
            nonzero = nonzero or h != 0
            line.append("w=%s: %d (%d,%d)" % (Fraction(w, 2), h, zdim, bdim))
        print("   n=%d  " % n + "   ".join(line))
    print("   -> nonzero classes exist on shell (e.g. n=1, w=0: Delta_a = eps_ab psi_b):", "PASS" if nonzero else "FAIL")
