"""
engine.py -- exact reduction of two-loop vacuum ("theta"/sunset skeleton) integrals
in d Euclidean dimensions to two masters, with exact rational dependence on d.

Conventions
-----------
Three lines carry Euclidean momenta k, l, q with k + l + q = 0 and
    x = k^2,  y = l^2,  z = q^2,
    k.l = (z - x - y)/2,   k.q = (y - x - z)/2,   l.q = (x - y - z)/2.

An integrand is an ordinary sympy expression which is a polynomial in x, y, z times
powers of the formal propagator symbols  Den(v, msq) := 1/(v + msq),  v in {x, y, z}.

Measure:  int_p := mu^{2 eps} (e^gamma/4 pi)^eps  int d^d p/(2 pi)^d ,  d = 3 - 2 eps.

Masters
-------
A(m)          = int_p 1/(p^2+m^2)                      = -m/(4 pi) + O(eps)        (A(0) = 0)
I(m1,m2,m3)   = int_k int_l 1/((x+m1^2)(y+m2^2)(z+m3^2))
              = 1/(16 pi^2) [ 1/(4 eps) + 1/2 + ln( mu/(m1+m2+m3) ) ] + O(eps)
(see 01_masters.py for the verification of both expansions; I(0,0,0) = 0 is scaleless.)

reduce_vacuum(expr) returns an expression linear in I(...) and bilinear in A(...),
whose coefficients are exact rational functions of d and of the parameters.

Everything is exact (sympy rationals); no floating point is used here.
"""
import sympy as sp
from functools import lru_cache
from itertools import product

d = sp.Symbol('d')
x, y, z = sp.symbols('x y z')
VARS = (x, y, z)

Den = sp.Function('Den')     # Den(v, msq) = 1/(v + msq)
I = sp.Function('I')         # sunset master, arguments = masses (not squared), sorted
A = sp.Function('A')         # tadpole master, argument = mass

# scalar products for k + l + q = 0
KL = (z - x - y) / 2
KQ = (y - x - z) / 2
LQ = (x - y - z) / 2

_v = sp.Symbol('v_pf')


def _mass(msq):
    """mass from mass^2 (parameters are declared positive)."""
    msq = sp.factor(msq)
    if msq == 0:
        return sp.Integer(0)
    return sp.powdenest(sp.sqrt(msq), force=True)


@lru_cache(maxsize=None)
def _pf_univ(power, dens):
    """Partial fractions of v^power / prod (v+msq)^n.
    dens: tuple of (msq, n).  Returns (poly, poles):
       poly : dict  p -> coefficient   (coefficient of v^p)
       poles: dict (msq, n) -> coefficient of 1/(v+msq)^n
    """
    if not dens:
        return {power: sp.Integer(1)}, {}
    f = _v ** power
    for msq, n in dens:
        f = f / (_v + msq) ** n
    ap = sp.apart(sp.together(f), _v)
    poly, poles = {}, {}
    for t in sp.Add.make_args(ap):
        num, den = sp.fraction(sp.together(t))
        if den.has(_v):
            P = sp.Poly(den, _v)
            n = P.degree()
            lc = P.LC()
            msq = sp.cancel(P.coeff_monomial(_v ** (n - 1)) / (n * lc)) if n >= 1 else 0
            assert sp.cancel(sp.together(lc * (_v + msq) ** n - den)) == 0, (t, "unexpected denominator")
            assert not num.has(_v), (t, "numerator depends on v")
            key = (sp.factor(msq), n)
            poles[key] = poles.get(key, 0) + sp.cancel(num / lc)
        else:
            Pn = sp.Poly(sp.expand(num), _v)
            for (p,), c in Pn.terms():
                poly[p] = poly.get(p, 0) + sp.cancel(c / den)
    return poly, poles


@lru_cache(maxsize=None)
def _T_over_A(n, j):
    """ T(n,j;m)/A(m) / (m^2)^(j-n+1),  T(n,j;m) = int_p (p^2)^j/(p^2+m^2)^n  (exact in d)."""
    r = sp.gamma(d / 2 + j) * sp.gamma(n - j - d / 2) / (sp.gamma(d / 2) * sp.gamma(n) * sp.gamma(1 - d / 2))
    return sp.factor(sp.gammasimp(r))


def _TT(m1sq, n1, m2sq, n2, p):
    """ int_{p1} int_{p2} ((p1+p2)^2)^p / ((p1^2+m1^2)^n1 (p2^2+m2^2)^n2), exact in d."""
    if m1sq == 0 or m2sq == 0:
        return sp.Integer(0)          # scaleless factor
    m1, m2 = _mass(m1sq), _mass(m2sq)
    tot = 0
    for i in range(p + 1):
        for j in range(p + 1 - i):
            r = p - i - j
            if r % 2:
                continue             # odd powers of p1.p2 vanish
            s = r // 2
            multin = sp.factorial(p) / (sp.factorial(i) * sp.factorial(j) * sp.factorial(r))
            ang = sp.rf(sp.Rational(1, 2), s) / sp.rf(d / 2, s)      # <(p1.p2)^(2s)> = (p1^2 p2^2)^s * ang
            c = multin * 2 ** r * ang
            t1 = _T_over_A(n1, i + s) * m1sq ** (i + s - n1 + 1)
            t2 = _T_over_A(n2, j + s) * m2sq ** (j + s - n2 + 1)
            tot += c * t1 * t2
    return sp.factor(tot) * A(m1) * A(m2)


def _sunset(keys):
    """master for 1/((x+a)^n1 (y+b)^n2 (z+c)^n3)"""
    (a, n1), (b, n2), (c, n3) = keys
    if (n1, n2, n3) != (1, 1, 1):
        raise NotImplementedError("sunset with raised propagators: %s" % (keys,))
    ms = sorted([_mass(a), _mass(b), _mass(c)], key=sp.default_sort_key)
    if all(m == 0 for m in ms):
        return sp.Integer(0)          # scaleless
    return I(*ms)


def _parse_term(term):
    coef = sp.Integer(1)
    pw = {v: 0 for v in VARS}
    dens = {v: {} for v in VARS}
    for f in sp.Mul.make_args(term):
        b, e = f.as_base_exp()
        if b in pw:
            assert e.is_Integer and e >= 0, (term, "negative power of x,y,z: use Den")
            pw[b] += int(e)
        elif isinstance(b, sp.Function) and b.func == Den:
            v, msq = b.args
            assert e.is_Integer and e >= 1
            msq = sp.factor(msq)
            dens[v][msq] = dens[v].get(msq, 0) + int(e)
        else:
            assert not f.has(x, y, z), (term, f)
            coef *= f
    return coef, pw, dens


def reduce_vacuum(expr):
    """Reduce an integrand (see module docstring) to masters.  Exact in d."""
    expr = sp.expand(expr)
    out = {}
    for term in sp.Add.make_args(expr):
        if term == 0:
            continue
        coef, pw, dens = _parse_term(term)
        pfs = []
        for v in VARS:
            poly, poles = _pf_univ(pw[v], tuple(sorted(dens[v].items(), key=lambda kv: sp.default_sort_key(kv[0]))))
            opts = [('poly', p, c) for p, c in poly.items()] + [('pole', k, c) for k, c in poles.items()]
            pfs.append(opts)
        for combo in product(*pfs):
            c = coef
            for o in combo:
                c = c * o[2]
            kinds = [o[0] for o in combo]
            npole = kinds.count('pole')
            if npole == 3:
                val = _sunset([o[1] for o in combo])
            elif npole == 2:
                (a, n1), (b, n2) = [o[1] for o in combo if o[0] == 'pole']
                p = [o[1] for o in combo if o[0] == 'poly'][0]
                val = _TT(a, n1, b, n2, p)
            else:
                val = 0               # at least one scaleless one-loop factor
            if val == 0:
                continue
            # split val into (coefficient, master monomial)
            cc, mm = val.as_independent(*[a_ for a_ in val.atoms(sp.Function)], as_Add=False)
            out[mm] = out.get(mm, 0) + c * cc
    res = 0
    for mm, c in out.items():
        c = sp.factor(sp.cancel(sp.together(c)))
        if c != 0:
            res += c * mm
    return res


# ----------------------------------------------------------------------------------------
# epsilon expansion of a reduced expression
# ----------------------------------------------------------------------------------------
eps = sp.Symbol('epsilon')
mu = sp.Symbol('mu', positive=True)


def masters_in(expr):
    return sorted(expr.atoms(sp.Function), key=sp.default_sort_key)


def expand_eps(reduced, subs_d=None):
    """Laurent expansion at d = 3 - 2 eps of a reduced expression.
    Returns (pole, finite): reduced = pole/eps + finite + O(eps), both multiplied out,
    in units where the common factor 1/(16 pi^2) has been REMOVED:
        reduced = (1/(16 pi^2)) * ( pole/eps + finite ) + O(eps).
    """
    reduced = sp.expand(reduced)
    pole, fin = 0, 0
    funcs = [f for f in reduced.atoms(sp.Function) if f.func in (I, A)]
    # sunset terms
    poly = sp.collect(reduced, [f for f in funcs if f.func == I], evaluate=False)
    rest = poly.pop(sp.Integer(1), 0)
    for f, c in poly.items():
        assert f.func == I
        c = sp.together(c)
        c0 = sp.simplify(c.subs(d, 3))
        c1 = sp.simplify(sp.diff(c, d).subs(d, 3))
        msum = sum(m_.subs(d, 3) for m_ in f.args)     # masses may depend on d (prescription N2)
        pole += c0 / 4
        fin += c0 * (sp.Rational(1, 2) + sp.log(mu / msum)) + (-2) * c1 * sp.Rational(1, 4)
    # tadpole^2 terms: A(m) A(m') -> m m' /(16 pi^2)
    rest = sp.expand(rest)
    for term in sp.Add.make_args(rest):
        if term == 0:
            continue
        c, mm = term.as_independent(*[f for f in term.atoms(sp.Function)], as_Add=False)
        aa = sp.Integer(1)
        for f in sp.Mul.make_args(mm):
            b, e = f.as_base_exp()
            assert b.func == A, term
            aa *= (b.args[0].subs(d, 3)) ** e
        fin += sp.simplify(c.subs(d, 3)) * aa
    return sp.simplify(pole), sp.simplify(sp.expand(fin))


def sunset_coefficient_sum(reduced):
    """Sum of the coefficients of all sunset masters (function of d): the pole of
    `reduced` is  (1/(16 pi^2)) * (1/(4 eps)) * [this sum at d=3]."""
    reduced = sp.expand(reduced)
    funcs = [f for f in reduced.atoms(sp.Function) if f.func == I]
    poly = sp.collect(reduced, funcs, evaluate=False)
    poly.pop(sp.Integer(1), 0)
    return sp.factor(sum(poly.values()))


# ----------------------------------------------------------------------------------------
# one-loop vacuum integrals (used for one-loop self-energies at zero external momentum)
# ----------------------------------------------------------------------------------------
def reduce_oneloop(expr):
    """int_p of a polynomial in x = p^2 times Den(x, msq) powers  ->  sum of coefficients * A(m).
    Exact in d."""
    expr = sp.expand(expr)
    res = 0
    for term in sp.Add.make_args(expr):
        if term == 0:
            continue
        coef, pw, dens = _parse_term(term)
        assert pw[y] == 0 and pw[z] == 0 and not dens[y] and not dens[z]
        poly, poles = _pf_univ(pw[x], tuple(sorted(dens[x].items(), key=lambda kv: sp.default_sort_key(kv[0]))))
        for (msq, n), c in poles.items():
            if msq == 0:
                continue
            res += coef * c * _T_over_A(n, 0) * msq ** (1 - n) * A(_mass(msq))
    funcs = sorted(res.atoms(sp.Function), key=sp.default_sort_key) if res != 0 else []
    return sp.collect(sp.expand(res), funcs, sp.factor)


def oneloop_value_d3(reduced):
    """limit d -> 3 of a reduced one-loop expression, using the exact tadpole
    A(m) = (m^2)^(d/2-1) Gamma(1-d/2)/(4 pi)^(d/2)   (coefficients may have removable 1/(d-3))."""
    ex = reduced.replace(A, lambda m_: (m_ ** 2) ** (d / 2 - 1) * sp.gamma(1 - d / 2) / (4 * sp.pi) ** (d / 2))
    return sp.simplify(sp.limit(ex, d, 3))
