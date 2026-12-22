"""Arithmetic cross-check for the raw and compatible-primitive support comparisons."""
import argparse
from fractions import Fraction
import json
from pathlib import Path

import numpy as np

WORK = Path(__file__).resolve().parent
A_WORK = WORK.parents[1] / 'two-loop-A' / 'work'


def read(path):
    return json.loads(path.read_bytes())


def euler_fixture():
    metric = np.diag([-1] + [1]*10)
    h = np.diag([0,0,1,-1] + [0]*7)
    assert np.trace(metric @ h) == 0
    result = []
    for x in [1,2]:
        p = np.array([1,x] + [0]*9)
        flat = metric @ p
        norm = int(flat @ p)
        hp = h @ flat
        assert not hp.any()
        trace = int(np.trace(metric @ h))
        einstein = (norm*h - np.outer(p,hp) - np.outer(hp,p) + trace*np.outer(p,p)
                    - metric*(norm*trace - flat @ hp))
        assert np.array_equal(einstein, norm*h)
        result.append({'p_squared':norm, 'einstein_22':int(einstein[2,2]),
                       'contraction_with_h':int(np.trace(metric @ h @ metric @ einstein))})
    assert [r['contraction_with_h'] for r in result] == [0,6]
    return result


def certificate():
    raw = read(WORK / 'B15-raw-euler.json')['by_histogram']
    ten = read(WORK / 'B15-undifferentiated-ten.json')['visible_ten_field_euler_ranks']
    row = {tuple(r[:3]):r[5] for r in raw if r[2]%2}
    nine_screened = 2 + row[0,8,1] + min(row[1,7,1], row[2,6,1])
    ten_susy = 1 + min(r[5] for r in ten if r[2]%2)
    ten_all = 1 + min(q for r in ten for q in ([r[5]] if r[2]%2 else r[3:5]))
    basic = 1 + min(r[5] for r in raw+ten if r[2]%2 and sum(r[:3]) >= 7)
    screened_total = 1 + min(nine_screened,ten_susy)
    chi_total = min(ten_all, screened_total)
    assert (basic, screened_total, chi_total) == (
        182674697465703, 1942052825655645182, 57243556239180340)
    a19 = read(A_WORK / 'A0019-symmetric-price.json')
    a20 = read(A_WORK / 'A0020-price-gale31.json')
    assert a20['total'] == a20['lower'] + a20['upper'] == 8797195
    price = read(WORK / 'B15-prices.json')
    fee = price['raw_primary_including_derivative_parameter_by_top_SUSY_grade']
    best = min(Fraction(fee[str(n)]['seconds_exact_at_tariffs']) for n in range(7,11))
    ratio = best / Fraction(price['A19_forecast_exact_decimal'])
    sparse = read(WORK / 'B15-divided-upper.json')
    assert sparse['with_A20_flag_upper_only'] == 13*a20['lower'] + a20['upper']
    return {'direct_raw_all_normalizations':basic, 'nonzero_screened_highest_susy_nine_raw':nine_screened,
        'nonzero_screened_highest_susy_ten_raw':ten_susy, 'nonzero_screened_total':screened_total,
        'chi9_zero_no_screened_total':ten_all, 'chi9_zero_every_raw_normalization':chi_total,
        'A19_lower_upper_total':[a19['elementary_lower'],a19['elementary_upper'],a19['total']],
        'A20_regular_lower_upper_total':[a20['lower'],a20['upper'],a20['total']],
        'raw_floor_divided_by_A19_lower':str(Fraction(basic,a19['elementary_lower'])),
        'raw_floor_divided_by_A19_total':str(Fraction(basic,a19['total'])),
        'raw_floor_divided_by_A20_regular_total':str(Fraction(basic,a20['total'])),
        'hypothetical_sitewise_raw_simulator_uniform_width_at_least':
            (basic+a20['total']-1)//a20['total'],
        'graph_floor_divided_by_A19_graph_forecast':str(ratio),
        'rational_TT_witness':euler_fixture()}


if __name__ == '__main__':
    args = argparse.ArgumentParser()
    args.add_argument('--verify',action='store_true')
    verify = args.parse_args().verify
    receipt = WORK / 'B15-scopes.json'
    out = certificate()
    if verify:
        assert read(receipt) == out
    else:
        receipt.write_bytes((json.dumps(out,indent=2,sort_keys=True)+'\n').encode())
    print(json.dumps(out,sort_keys=True))

