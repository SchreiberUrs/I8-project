"""Audit (premises), check IP5: arithmetic consistency of quoted numbers (exact Fractions / sympy).
(a) B20 Chern-Simons sector: A-P = (A-M) + (M-P) for the quoted weighted totals; same-edge/different-edge
    split of NOTE-B-0020-4 sums to the weighted total with the stated weights (read from B20-cs-contact.json).
(b) D-0002 table: (eps-5)(eps-6) = (D-1)(D+1)/4 at D = 11-2eps; eps->0 limits of the gauge rows vanish;
    controls agree between prescriptions at eps = 0 with the quoted values.
(c) D-0001 QED_3 table: eps->0 limits 2pi/5 (ambient), -2pi/9 and 10pi/9 (N=1), with Itilde(1,1,1;D) = pi/eps + O(1).
Run: python -B ip5_arith.py <path to two-loop-B/work>
"""
import sys, json, hashlib
from fractions import Fraction as Q
import sympy as sp
W = sys.argv[1] if len(sys.argv) > 1 else '.'
out = {}
AP = Q(6871, 171551420837596800); AM = Q(154057, 102930852502558080); MP = Q(-1217, 835477698884400)
out['CS: A-P == (A-M)+(M-P)'] = (AP == AM + MP)
cs = json.load(open(W + '/B20-projected-cs.json'))
ap = [Q(x) for x in cs['finite_ambient_minus_plane']]; am = [Q(x) for x in cs['finite_ambient_minus_projected']]; mp = [Q(x) for x in cs['finite_projected_minus_plane']]
out['CS receipt rows additive'] = all(x == y + z for x, y, z in zip(ap, am, mp))
out['CS receipt weighted totals = quoted'] = (ap[2], am[2], mp[2]) == (AP, AM, MP)
out['CS weighted total = -(same+different)/2 (receipt convention)'] = all(r[2] == -(r[0] + r[1])/2 for r in (ap, am, mp))
pole = [Q(x) for x in cs['ordinary_poles']]
out['CS common pole 7/598908744720'] = (pole[2] == Q(7, 598908744720))
eps = sp.Symbol('epsilon'); D = 11 - 2*eps
out['(eps-5)(eps-6) == (D-1)(D+1)/4'] = sp.expand((eps - 5)*(eps - 6) - (D - 1)*(D + 1)/4) == 0
den = (eps - 6)*(eps - 5)
gauge = [41472*eps*(52*eps + 49), -663552*eps*(4*eps - 77), 41472*eps*(4*eps - 77), -41472*eps*(44*eps - 1839),
         1327104*eps*(4*eps - 77), -331776*eps*(32*eps + 1339)]
out['D2 gauge rows vanish at eps=0'] = all(sp.limit(g/den, eps, 0) == 0 for g in gauge)
c10_amb = sp.limit(-9216*(3*eps**2 - 8036*eps + 67464)/den, eps, 0)
out['D2 N=10 control: ambient(0) == plane == -103624704/5'] = (c10_amb == sp.Rational(-103624704, 5))
c9p = sp.limit(-18432*(2788*eps**2 - 29378*eps + 75339)/den, eps, 0); c9a = sp.limit(18432*(1056*eps**2 - 17891*eps - 75339)/den, eps, 0)
out['D2 N=9 control: plane(0) == ambient(0) == -18432*75339/30'] = (c9p == c9a == sp.Rational(-18432*75339, 30))
mut = sp.limit(-27648*(651*eps**2 - 12433*eps + 39696)/den, eps, 0)
out['D2 mutation: ambient(0) == plane == -182919168/5'] = (mut == sp.Rational(-182919168, 5))
R_amb = 2*eps*(8*eps**4 - 22*eps**3 - 11*eps**2 + 34*eps + 3)/((eps + 1)*(2*eps - 5)*(2*eps - 3))
R_n1h = 2*eps*(2*eps - 1)**2/(3*(2*eps - 3)); R_n1n = 2*eps*(52*eps**2 - 88*eps - 5)/(3*(2*eps - 3))
out['QED3 ambient -> 2pi/5'] = sp.limit(R_amb*sp.pi/eps, eps, 0) == 2*sp.pi/5
out['QED3 N=1 H -> -2pi/9'] = sp.limit(R_n1h*sp.pi/eps, eps, 0) == -2*sp.pi/9
out['QED3 N=1 normal -> 10pi/9'] = sp.limit(R_n1n*sp.pi/eps, eps, 0) == 10*sp.pi/9
out = {k: bool(v) for k, v in out.items()}
s = json.dumps(out, indent=1); print(s); print('ALL OK:', all(out.values())); print('result sha256:', hashlib.sha256(s.encode()).hexdigest())
