"""Diagnostic for qed3_twoloop.py: per-diagram contributions to Pi^{00}(0) in GR_N2 (must cancel only in the sum)."""
import sympy as sp, hashlib, io, contextlib
buf = io.StringIO()
with contextlib.redirect_stdout(buf):
    import qed3_twoloop as Q
parts = Q.NUM[(0, 0)]
out = []
for scheme in ('GR_N2', 'ambient'):
    for pw, pp in parts.items():
        v = Q.integrate(pp, pw, scheme)
        out.append((scheme, pw, str(sp.factor(v))))
        print(scheme, 'diagram powers', pw, ':', sp.factor(v))
canon = repr(out)
print('result sha256:', hashlib.sha256(canon.encode()).hexdigest())
# numeric leading behaviour (R at eps = 0 and eps = 1/10) of each diagram for GR_N2 component (0,0)
for scheme in ('GR_N2', 'ambient'):
    vals = [Q.integrate(pp, pw, scheme) for pw, pp in parts.items()]
    for e0 in (sp.Rational(1, 10), sp.Rational(1, 1000)):
        print(scheme, 'eps =', e0, ': per-diagram R =', [sp.N(v.subs(Q.eps, e0), 12) for v in vals], ' sum =', sp.N(sum(vals).subs(Q.eps, e0), 12))
