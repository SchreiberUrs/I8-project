#!/usr/bin/env python3
"""G3a.1 independent exact check of the scalar cancellation-condition normalization.

Auditor's script (audit-paper3-g3a). Written from scratch; imports nothing from
the audited replays. Uses sympy exact arithmetic only (no floating point).

Checks:
  N1  96^3/2 = 442368, 384^3/2 = 28311552
  N2  CPY convention 2k^2=(2pi)^5 l11^9 vs Polchinski 2k^2=(2pi)^8 lP^9:
      alpha = l11^6/384 = pi^2 lP^6/96
  N3  q2 = -mu alpha^3 A with mu=-2  ->  pi^6 lP^18/442368 A = l11^18/28311552 A
  N4  hbar form  hbar^2 k^4 A/(7247757312 pi^10)
  N5  BDDPR pole prefactor, kappa_B = 2 kappa_11, h2 = pi^6 lP^18/71165952000,
      Q = q2/h2 = 160875 A
  N6  3/10 ratio of D6R4 to (R4)^2 in CPY normalization (both presentations)
  N7  GPW coefficient a = (4 pi k^2)^{2/3}/((2pi)^4 3^2 2^13) = pi^2 lP^6/18432,
      beta = 384 a = pi^2 lP^6/48, alpha = 192 a
  N8  HLS characteristic coupling: coefficient of C^X_raw = -pi^2 lP^6/48 in the
      -CGG/6 convention, identical to GPW's -384 a (sign and magnitude);
      after C -> -C: beta = +pi^2 lP^6/48 and C^I8 coefficient -(2pi)^6 lP^6
  N9  IIA lift (GGV/RT matching): with Polchinski 2k10^2=(2pi)^7 gs^2 a'^4,
      R11 = gs sqrt(a'), lP^6 = gs^2 a'^3, and the 11d stu coefficient equals the
      IIA one-loop coefficient 4 zeta(2) (a'/4)^3 gs^2 ; tree coefficient
      2 zeta(3)(a'/4)^3 from the Virasoro-Shapiro factor; Gross-Witten action
      coefficient zeta(3) a'^3/(3*2^11) times 192 equals the tree stu coefficient
  N10 mu = xi (sigma t0)^3/g0 = -2, convention invariance sigma*t0 = 1/2
  N11 K4 = 4! 64^2/(192*2^4) = 32
  N12 b in beta = b (hbar k^2)^{2/3} (Stage-1 notation) for the unit-X source and
      for the amplitude-normalized parameter alpha.
Exit code 0 iff all assertions pass. Writes a JSON receipt if --out is given.
"""
import json, sys, hashlib
import sympy as sp

pi = sp.pi
lP, l11, kap, hbar, gs, ap, eps, A = sp.symbols('lP l11 kappa hbar g_s alphap epsilon A', positive=True)
s, t = sp.symbols('s t')
res = {}

def chk(name, cond, detail):
    assert cond, name
    res[name] = detail

# N1
chk('N1', sp.Integer(96)**3/2 == 442368 and sp.Integer(384)**3/2 == 28311552,
    {'96^3/2': 442368, '384^3/2': 28311552})

# N2: from 2k^2 = (2pi)^5 l11^9 = (2pi)^8 lP^9  ->  l11^9 = (2pi)^3 lP^9
l11_6 = sp.simplify(((2*pi)**3*lP**9)**sp.Rational(2, 3))
alpha = sp.simplify(l11_6/384)
chk('N2', sp.simplify(alpha - pi**2*lP**6/96) == 0, {'l11^6': str(l11_6), 'alpha': str(alpha)})

# N3
mu = sp.Integer(-2)
q2 = sp.simplify(-mu*alpha**3*A)   # cancellation: q2 + mu alpha^3 A = 0
chk('N3', sp.simplify(q2 - pi**6*lP**18*A/442368) == 0 and
    sp.simplify(-mu*(l11**6/384)**3*A - l11**18*A/28311552) == 0,
    {'q2': str(q2)})

# N4: lP^9 = 2 hbar k^2/(2pi)^8
lP18 = (2*hbar*kap**2/(2*pi)**8)**2
q2h = sp.simplify(pi**6*lP18*A/442368)
chk('N4', sp.simplify(q2h - hbar**2*kap**4*A/(7247757312*pi**10)) == 0, {'q2(hbar)': str(q2h)})

# N5: BDDPR eq (4.3) prefactor with (kappa_B/2)^6, kappa_B = 2 kappa_11, at hbar=1
k2 = (2*pi)**8*lP**9/2          # kappa_11^2
H = (k2**3)*pi/(48*(4*pi)**11*5791500)   # epsilon stripped
H_lp = sp.simplify(H)
h2 = sp.simplify(H/k2)            # remove (kappa_B/2)^2 = kappa_11^2 of the 4-pt tree
Q = sp.simplify(q2/h2)
chk('N5', sp.simplify(H_lp - pi**14*lP**27/555984000) == 0 and
    sp.simplify(h2 - pi**6*lP**18/71165952000) == 0 and sp.simplify(Q - 160875*A) == 0 and
    2**8*48*5791500 == 71165952000 and 442368*160875 == 71165952000,
    {'H': str(H_lp), 'h2': str(h2), 'Q': str(Q)})

# N6: 3/10
r1 = sp.Rational(1, 491520)/sp.Rational(1, 384)**2
d6 = sp.Rational(1, 15*2**15)*l11**12
d6_lp = sp.simplify(d6.subs(l11, (2*pi)**sp.Rational(1, 3)*lP))
r2 = sp.simplify(d6_lp/alpha**2)
chk('N6', r1 == sp.Rational(3, 10) and r2 == sp.Rational(3, 10) and 15*2**15 == 491520 and
    sp.simplify(d6_lp - pi**4*lP**12/30720) == 0,
    {'ratio': '3/10', 'D6R4 coefficient (lP)': str(d6_lp)})

# N7: GPW
a = sp.simplify((4*pi*k2)**sp.Rational(2, 3)/((2*pi)**4*3**2*2**13))
chk('N7', sp.simplify(a - pi**2*lP**6/18432) == 0 and sp.simplify(384*a - pi**2*lP**6/48) == 0
    and sp.simplify(192*a - alpha) == 0, {'a': str(a), 'beta=384a': str(sp.simplify(384*a))})

# N8: HLS (0810.2685 eqs 2.9-2.15 as transcribed in TWO-LOOP-STAGE1 Q5)
bHLS = sp.simplify((2*pi)**-2*(k2/(2*pi**2))**sp.Rational(2, 3))
# S_GS = -(2pi)^4 bHLS/(2k^2) int C^X8, X8 = Xraw/(192 (2pi)^4); inside 1/(2k^2):
coefX_raw_HLS = sp.simplify(-(2*pi)**4*bHLS/(192*(2*pi)**4))
coefX_raw_GPW = sp.simplify(-384*a)
# after C -> -C (positive CFF convention): +pi^2 lP^6/48 ; I8 = -Xraw/(192(2pi)^4)
beta_pos = -coefX_raw_HLS
coef_I8_pos = sp.simplify(beta_pos*(-192*(2*pi)**4))
TM2 = sp.simplify((2*pi)**6*lP**6/(2*k2))
chk('N8', sp.simplify(bHLS - (2*pi)**2*lP**6) == 0 and
    sp.simplify(coefX_raw_HLS - coefX_raw_GPW) == 0 and
    sp.simplify(beta_pos - pi**2*lP**6/48) == 0 and
    sp.simplify(coef_I8_pos + (2*pi)**6*lP**6) == 0 and
    sp.simplify(TM2 - 1/((2*pi)**2*lP**3)) == 0,
    {'beta_HLS': str(bHLS), 'coef C^Xraw (HLS, -CGG/6)': str(coefX_raw_HLS),
     'coef C^Xraw (GPW, -CGG/6)': str(coefX_raw_GPW),
     'coef C^I8 (positive CFF)': str(coef_I8_pos)})

# N9: IIA lift
R11 = gs*sp.sqrt(ap)
k10sq2 = (2*pi)**7*gs**2*ap**4          # 2 kappa_10^2 (Polchinski 13.3.23)
k11sq2 = 2*pi*R11*k10sq2                 # 2 kappa_11^2 = 2 pi R * 2 kappa_10^2
lP9 = sp.simplify(k11sq2/(2*pi)**8)
lP6_iia = sp.simplify(lP9**sp.Rational(2, 3))
f11_iia = sp.simplify(pi**2*lP6_iia/96)
oneloop = sp.simplify(4*sp.zeta(2)*(ap/4)**3*gs**2)
# tree: Virasoro-Shapiro ratio prod Gamma(1-a's_i/4)/Gamma(1+a's_i/4), s+t+u=0
x = sp.symbols('x')
lg = sp.series(sp.loggamma(1 - x) - sp.loggamma(1 + x), x, 0, 5).removeO()
u = -s - t
tot = sp.expand(sum(lg.subs(x, ap*v/4) for v in (s, t, u)))
tree_coeff = sp.simplify(tot/(s*t*u))
gw = sp.zeta(3)*ap**3/(3*2**11)
chk('N9', sp.simplify(lP6_iia - gs**2*ap**3) == 0 and sp.simplify(f11_iia - oneloop) == 0 and
    sp.simplify(tree_coeff - 2*sp.zeta(3)*(ap/4)**3) == 0 and
    sp.simplify(192*gw - tree_coeff) == 0 and
    sp.simplify(oneloop/tree_coeff - pi**2*gs**2/(3*sp.zeta(3))) == 0,
    {'lP^6 (IIA units)': str(lP6_iia), '11d stu coefficient in IIA units': str(f11_iia),
     'IIA one-loop 4 zeta2 (a/4)^3 gs^2': str(oneloop), 'tree stu coefficient': str(tree_coeff),
     '192 x Gross-Witten': str(sp.simplify(192*gw))})

# N10
xi, sig, t0, g0 = 2, sp.Rational(1, 2), 1, sp.Rational(-1, 8)
mu_c = xi*(sig*t0)**3/g0
chk('N10', mu_c == -2 and sp.Rational(1, 16)*8 == sp.Rational(1, 2), {'mu': str(mu_c)})

# N11
chk('N11', sp.Rational(24*64**2, 192*16) == 32, {'K4': 32})

# N12: Stage-1 notation beta = b (hbar k^2)^{2/3}
lP6_h = (2*hbar*kap**2/(2*pi)**8)**sp.Rational(2, 3)
b_unitX = sp.simplify((pi**2/48)*lP6_h/(hbar*kap**2)**sp.Rational(2, 3))
b_amp = sp.simplify((pi**2/96)*lP6_h/(hbar*kap**2)**sp.Rational(2, 3))
chk('N12', sp.simplify(b_unitX - 2*b_amp) == 0,
    {'b (unit C^Xraw source)': str(b_unitX), 'b (amplitude-normalized alpha)': str(b_amp),
     'b_amp^3': str(sp.simplify(b_amp**3))})

out = {'script': 'g3a1_normalization_check.py', 'sympy': sp.__version__, 'all_pass': True,
       'results': res}
txt = json.dumps(out, indent=1, sort_keys=True)
print(txt)
if '--out' in sys.argv:
    p = sys.argv[sys.argv.index('--out') + 1]
    open(p, 'w').write(txt + '\n')
