"""Small exact consistency checks for G2.2-G2.4 (auditor, 19 Nov 2026). Pure Python."""
from fractions import Fraction as Q
from math import factorial, comb
out = {}
# G2.2 five fields: flag multidegrees (L0+d-8, T0-d) with L0=9+d/4, T0=11-d/4 (NOTE-B-0004-2)
out['five_flag_multidegrees'] = {d: (Q(9) + Q(d, 4) + d - 8, Q(11) - Q(d, 4) - d) for d in (0, 4, 8)}
# G2.2 six fields counting (NOTE-B-0004-3): spherical 96,97,115,25,14; even = 96+115+14; upper = even-96; 129-46
sph = [96, 97, 115, 25, 14]
out['six_even_columns'] = sph[0] + sph[2] + sph[4]
out['six_upper_space'] = out['six_even_columns'] - sph[0]
out['six_upper_bound_after_46'] = out['six_upper_space'] - 46
# G2.3 bounds bookkeeping
out['CHI9_leading'] = 184 + 941 + 1106
out['CHI9_target'] = 184 + 941 + 1106 + 2 + 1
out['upper_bound_B5'] = 2231 - 761 + 2
out['upper_bound_CHI9'] = 2234 - 762
out['image_761'] = 340 + 418 + 3
out['label11_incidence'] = (1273 + 213, 599 + 665 + 222)
eq_old, eq_new = 38 + 75 + 490 + 116 + 70 + 647, 38 + 75 + 490 + 116 + 70 + 662
corr = {'released_761': 761, 'NOTE7_779': 358 + 418 + 3, 'NOTE8_783': 362 + 418 + 3}
out['NOTE9_rank_sums'] = {f'{e}+{k}': e + v for e in (eq_old, eq_new) for k, v in corr.items()}
out['NOTE5_bound'] = 2231 - 715 - 761 + 1
out['NOTE6_bound'] = 2231 - 1369 - 761 + 1
out['NOTE7_bound'] = 2231 - 1420 - 779 + 1
out['NOTE8_bound'] = 2231 - 1436 - 783 + 1
# G2.4 collinear (8,1) hook: overlap row vs archived collinear row (NOTE-B-0005-2)
a = [Q(8), Q(18, 7), Q(0), Q(192), Q(-72), Q(0)]
b = [Q(-20, 3), Q(-15, 7), Q(0), Q(-160), Q(60), Q(0)]
out['collinear_ratio'] = sorted({str(x / y) for x, y in zip(a, b) if y}), all((x == 0) == (y == 0) for x, y in zip(a, b))
# G2.5 3330 connecting weight w(h)=(h-1)!(8-h)!/8! ; -3 w(3) C(8,3) ; recurrence (8-h)w(h+1)=h w(h)
w = lambda h: Q(factorial(h - 1) * factorial(8 - h), factorial(8))
out['3330_high_factor'] = str(-3 * w(3) * comb(8, 3))
out['3330_recurrence_ok'] = all((8 - h) * w(h + 1) == h * w(h) for h in range(1, 8))
# sum of cubes identity used for the 3330 wall: c1+c2+c3=0 => sum c^3 = 3 prod c
import random
R = random.Random(1)
ok = True
for _ in range(100):
    c1, c2 = Q(R.randint(-50, 50), R.randint(1, 9)), Q(R.randint(-50, 50), R.randint(1, 9)); c3 = -c1 - c2
    ok &= (c1**3 + c2**3 + c3**3 == 3 * c1 * c2 * c3)
out['sum_cubes_identity'] = ok
# Completeness counts (B7): lower ends of local H1 intervals; 189-10
out['B7_sum_lower'] = 5 + 36 + 21 + 99 + 28
out['B7_codim'] = out['B7_sum_lower'] - 10
for k, v in out.items(): print(k, ':', v)
