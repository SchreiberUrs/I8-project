"""G3b audit (G3b.1/G3b.3/G3b.4): exact recomputation of the counting and price arithmetic quoted in
REPORT-A-0012/-0013/-0015, NOTES A-0012-24/-25, A-0013-2/-10/-12/-14 and paper 3, from the integers printed there.
Usage: python3 -B g3b_arith.py <A0013-block-price.json> <A0013-transfer-sensitivity.json> <out.json>
"""
import sys, json
from fractions import Fraction as F
out = {}; ok = {}
# NOTE-A-0012-25: singleton interpolation dimensions n=1..8, plus rigid
sing = [4, 2582, 2628122, 2822807719, 2350057874223, 1275109685457516, 432101422762705025, 94137601153450691216]
rigid = 19185386415606354
ok['A12_local_primary_rows'] = sum(sing) == 94570980038782166407
ok['A12_total_probe_design'] = sum(sing) + rigid == 94590165425197772761
# NOTE-A-0012-24: rank endpoints
V = {4: 629656, 5: 621640282, 6: 465876148562, 7: 216857361809279, 8: 61122411629429274, 9: 10945367929047709231}
Wp = {4: 957, 5: 1822538, 6: 1244583761, 7: 263495587905, 8: 19764446231877, 9: 599506829921106}
lower = sum(V[k] - Wp[k] for k in V)
out['A12_rank_lower_recomputed'] = lower
ok['A12_rank_lower_endpoint'] = lower == 11006088128519218140
upper = 11006707664537367033
out['A12_upper_minus_sumV'] = upper - sum(V.values())
ok['A12_upper_endpoint_equals_stationary_ceiling_plus_O'] = upper == 11006707664537367032 + 1
out['A12_endpoint_gap'] = upper - lower
ok['A12_gap_percent_0.00563'] = round(100*(upper - lower)/upper, 5) == 0.00563
# NOTE-A-0013-2/-10: partial-action dims a_k (form-Ward screened) and physical Ward dims w_k
a = {4: 190781, 5: 134062747, 6: 78608270116, 7: 27208733683635, 8: 5279102189706829, 9: 606857006427981758}
resid = sum(a[k] - Wp[k] for k in a)
out['A13_residual_rank_lower_recomputed'] = resid
ok['A13_residual_rank_lower_bound'] = resid == 611543860075747722
u = {}; acc = 11 + 737 + 1
for k in range(4, 10):
    u[k] = acc; acc += Wp[k]
out['A13_u_k'] = u; out['A13_u_9_plus_w9'] = acc
ok['A13_extra_local_bounds'] = [u[k] for k in range(4, 10)] == [749, 1706, 1824244, 1246408005, 264741995910, 20029188227787]
ok['A13_rigid_probes_equal_u_after_nine'] = acc == 619536018148893
ok['A13_support_ceiling_equals_residual_plus_rigid'] = resid + acc == 612163396093896615
ok['A13_support_gap_equals_A12_rank_gap'] = (612163396093896615 - 611543860075747722) == (upper - lower) == 619536018148893
# Ward screen ceiling vs design
out['A13_ward_screen_ratio'] = float(F(94590165425197772761, 3198123433590547908))
# price arithmetic
alloc = 2*86400*1000
bp = json.load(open(sys.argv[1])); ts = json.load(open(sys.argv[2]))
mods = {k: v['sum_seconds'] for k, v in bp['models'].items()}
out['A13_models_sum_seconds'] = mods
ok['A13_quoted_7.7008e29'] = round(mods['graded_Ward,B9.3,given_duals']/1e29, 4) == 7.7008
ok['A13_quoted_7.7276e29'] = round(mods['graded_Ward,ordinary,given_duals']/1e29, 4) == 7.7276
ok['A13_quoted_3.6035e30'] = round(mods['fixed_A12,B9.3,given_duals']/1e30, 4) == 3.6035
ok['A13_quoted_3.6061e30'] = round(mods['fixed_A12,ordinary,given_duals']/1e30, 4) == 3.6061
ok['A13_quoted_2.2952e30'] = round(mods['graded_Ward,B9.3,one_prime']/1e30, 4) == 2.2952
ok['A13_quoted_2.2980e30'] = round(mods['graded_Ward,ordinary,one_prime']/1e30, 4) == 2.2980
ok['A13_quoted_2.3060e30_both'] = round(mods['graded_Ward,B9.3,rational_proxy']/1e30, 4) == round(mods['graded_Ward,ordinary,rational_proxy']/1e30, 4) == 2.3060
ok['A13_quoted_dense_1.1041e43'] = round(bp['graded_dense_reference']['one_prime_seconds']/1e43, 4) == 1.1041
ok['A13_quoted_dense_rational_3.4784e44'] = round(bp['graded_dense_reference']['rational_proxy_seconds']/1e44, 4) == 3.4784
ok['A13_all_direct_2.3393e30'] = round(bp['direct_seconds']['graded_Ward_direct']/1e30, 4) == 2.3393
ok['A13_largest_ninth_rank'] = bp['graded_dense_reference']['biggest_pure_ninth_local_rank'] == 112909297744210058
out['A13_factor_over_two_day_1000_core'] = mods['graded_Ward,B9.3,given_duals']/alloc
ok['A13_factor_4.46e21'] = round(out['A13_factor_over_two_day_1000_core']/1e21, 2) == 4.46
other = ts['routes']['graded_Ward,B9.3,given_duals']['whole_other_physical_seconds']
ok['A13_other_physical_4.8016e29'] = round(other/1e29, 4) == 4.8016
out['A13_other_physical_factor_over_allocation'] = other/alloc
out['A13_tomography_days_at_1ns_1000_cores'] = 4405974921163766208*1e-9/1000/86400
ok['A13_51_days'] = round(out['A13_tomography_days_at_1ns_1000_cores']) == 51
out['dense_bytes_A12_lower_endpoint'] = 8*11006088128519218140**2
ok['A12_dense_9.69e38'] = round(out['dense_bytes_A12_lower_endpoint']/1e38, 2) == 9.69
out['dense_bytes_A13_ninth'] = 8*112909297744210058**2
ok['A13_dense_1.020e35'] = round(out['dense_bytes_A13_ninth']/1e35, 3) == 1.020
# A12 short bubble
ok['A12_short_bubble_sum_zero'] = F(584, 9) - F(8, 9) - 20 - 44 == 0
# four-particle (NOTE-A-0013-12/-14, A15)
def shape(s, t, uu):
    sig = s*s + t*t + uu*uu; return [sig**5, sig**2*(s*t*uu)**2]
r1, r2 = shape(36, 12, -48), shape(-4, 2, 2)
ok['A15_shape_determinant'] = r1[0]*r2[1] - r1[1]*r2[0] == 60484999423596901171200
mom = [(3, 0, 3), (0, -6, -6), (0, 2, -2), (-3, 4, 5)]
d3 = lambda p, q: p[0]*q[0] + p[1]*q[1] - p[2]*q[2]
ok['A13_fixture_null_conserved'] = all(d3(p, p) == 0 for p in mom) and all(sum(c) == 0 for c in zip(*mom))
ok['A13_fixture_stu'] = [2*d3(mom[0], p) for p in mom[1:]] == [36, 12, -48]
ok['A13_quartic_forecast_parts'] = 24233 + 22896 + 2628 == 49757
out['A15_two_fixture_days'] = 99513/86400
ok['A15_1.15_days'] = round(99513/86400, 2) == 1.15
A14 = (F(-23717, 39371740087680), F(-141289411, 5659687637604000))
A15c = (F(23717, 39371740087680), F(141289411, 5659687637604000))
ok['A15_compensation_is_minus_selfenergy'] = A15c == tuple(-x for x in A14)
# raw plane contact: y sigma2/4 with y = 1 - x^2, x=(z+1/z)/2 ; coefficient of z^-2 in y is -1/4
ok['A15_raw_contact_pole_minus_1_16'] = F(-1, 4)*F(1, 4) == F(-1, 16)
out['checks'] = ok; out['all_ok'] = all(ok.values())
json.dump(out, open(sys.argv[3], 'w'), indent=1, default=str)
print(json.dumps(ok, indent=0)); print('ALL OK' if out['all_ok'] else 'SOME FAILED')
print('upper-sumV', out['A12_upper_minus_sumV'], 'factor', out['A13_factor_over_two_day_1000_core'], out['A13_other_physical_factor_over_allocation'])
