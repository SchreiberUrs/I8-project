"""Exact bookkeeping: how c depends on the four reads; file values vs mine (both orientation conventions)."""
from fractions import Fraction as F
import sympy as sp
km, E, geo, J, K, smu, sga, v = sp.symbols('kappa_W E geo J K_read s_mu s_gamma v')
W = km*smu*sga/v; G = E*smu**2*sga/(geo*v); U = J*sga**3/v; K5 = K*smu**4*sga/v
inv = sp.simplify(K5**3*W**12/(G**12*U))
print('K5^3 W^12/(G^12 U) =', sp.factor(inv))
print('b_tw = K5 W^2/G^3 =', sp.factor(sp.simplify(K5*W**2/G**3)), '; heff^2/hbar^2 = G^3 U/W^6 =', sp.factor(sp.simplify(G**3*U/W**6)))
vals = {'file': dict(kappa_W=F(-1,4), E=F(-1,2), geo=2, J=1, K_read=-8),
        'mine (lowered forms)': dict(kappa_W=F(-1,4), E=F(-1,2), geo=2, J=-1, K_read=8),
        'mine, other pairing sign': dict(kappa_W=F(1,4), E=F(-1,2), geo=2, J=-1, K_read=8)}
base = dict(s_mu=F(-1,4), s_gamma=F(-1,8), v=F(-1,64))
for name, d in vals.items():
    sub = {**{sp.Symbol(k): sp.Rational(str(x)) for k, x in d.items()}, **{sp.Symbol(k): sp.Rational(str(x)) for k, x in base.items()}}
    print('%-26s c-invariant per (beta kappa)^3 = %s ; b_tw/(beta kappa) = %s ; G^3U/W^6 = %s' % (
        name, inv.subs(sub), (K5*W**2/G**3).subs(sub), (G**3*U/W**6).subs(sub)))
