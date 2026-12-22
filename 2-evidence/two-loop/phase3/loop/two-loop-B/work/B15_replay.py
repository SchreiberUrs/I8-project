"""Read-only B15 certificate replay. Use --record explicitly to publish a local receipt.

The standard replay checks the integral merge, both complete bounded CRT reconstructions,
all physical products, two finite-prime actual minors and all smaller certificates.
--full regenerates all 28 modular input blocks. --sample repeats the first, central and last
integral blocks. --integral regenerates all 2,530 orbit
computations over the integers. Either can run on its own with --ranks-only.
"""
import argparse
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys

import numpy as np
import B15_raw_euler as integral
import B15_portfolio_ranks as portfolio

WORK = Path(__file__).resolve().parent
TRACK = WORK.parent
LOOP = TRACK.parent
A_WORK = LOOP / 'two-loop-A' / 'work'
MANIFEST = WORK / 'B15-SHA256SUMS.txt'
SMALL = ('boson_dimensions', 'physical_products', 'gram_separation', 'extremal_physical',
         'low_stationary', 'soft_trade', 'multisoft', 'divided_upper', 'prices')


def read(path):
    return json.loads(path.read_bytes())


def digest(path):
    with path.open('rb') as stream:
        h = sha256()
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            h.update(block)
        return h.hexdigest()


def controls():
    for folder in (TRACK, LOOP):
        for name in ('STOP', 'PAUSE'):
            if (folder / name).is_file():
                raise RuntimeError(f'{folder / name} active')


def run_test(name, *args):
    controls()
    subprocess.run([sys.executable, '-B', str(WORK / name), *args], cwd=WORK,
                   stdout=subprocess.DEVNULL, check=True)
    print('Verified', name, *args, flush=True)


def compare_except(left, right, ignored):
    assert {k:v for k,v in left.items() if k not in ignored} == {
        k:v for k,v in right.items() if k not in ignored}


def rank_replay(full, rebuild_integral, sample=False):
    blocks = sorted((WORK / 'B15-euler-shards').glob('block-*.json'))
    parts = [read(p) for p in blocks]
    stored = read(WORK / 'B15-raw-euler.json')
    assert json.loads(json.dumps(integral.merge(parts))) == stored
    assert (len(blocks), stored['orbit_count'], stored['packing_bits'],
            stored['majorant_bits'], stored['controls']) == (102, 2530, 192, 157, [1]*4)
    run_test('B15_portfolio_ranks.py', '--replay')
    run_test('B15_portfolio_ranks.py', '--ten', '--replay')
    all_raw = read(WORK / 'B15-portfolio-ranks.json')
    ten = read(WORK / 'B15-undifferentiated-ten.json')
    primary = all_raw['primary_euler_histograms']
    low = [r for r in primary if sum(r[:3]) < 10]
    assert len(low) == 219 and low == stored['by_histogram']
    visible = low + ten['visible_ten_field_euler_ranks']
    expected = [46865588979, 3751087120746, 182674697465702, 5905207409500490,
                135941953981771830, 1942052825655645180]
    susy = [min(r[5] for r in visible if sum(r[:3]) == n and r[2] % 2) for n in range(5,11)]
    assert susy == expected
    ten_min = min(v for r in visible if sum(r[:3]) == 10
                  for v in ([r[5]] if r[2] % 2 else r[3:5]))
    assert ten_min == 57243556239180339
    info = {'integral_blocks':len(parts), 'integral_orbits':len(integral.orbits()),
            'integral_CRT_matching_histograms':len(low), 'visible_ten_histograms':len(visible)-len(low),
            'coordinate_exponent_bound':all_raw['coordinate_exponent_bound'],
            'bounded_CRT_product':all_raw['CRT_product'], 'dimension_majorant':all_raw['CRT_bound'],
            'susy_minimum_ranks_grades_5_to_10':susy, 'least_ten_rank_all_marks':ten_min,
            'total_raw_lower_bound':min(susy[2:])+1}
    assert int(info['bounded_CRT_product']) > 2*int(info['dimension_majorant'])
    if full:
        done = []
        for dirname, ten_mode in [('B15-portfolio-shards', False),
                                  ('B15-undifferentiated-shards', True)]:
            for path in sorted((WORK / dirname).glob('*.json')):
                controls()
                old = read(path)
                fresh = portfolio.one_mod(old['grid'], old['prime'], undifferentiated=ten_mode)
                compare_except(fresh, old, {'seconds'})
                done.append([dirname, old['grid'], old['prime'], digest(path)])
                print('Regenerated', dirname, path.stem, flush=True)
        assert len(done) == 28
        info['fresh_modular_blocks'] = done
    if rebuild_integral or sample:
        done = []
        indices = range(len(parts)) if rebuild_integral else (0, len(parts)//2, len(parts)-1)
        for i in indices:
            path, old = blocks[i], parts[i]
            controls()
            result = integral.counts(old['start'], old['end'])
            compare_except(result, old, {'CPU_seconds'})
            done.append([old['start'],old['end'],digest(path)])
            print('Regenerated integral orbits', old['start'], old['end'], flush=True)
        info['fresh_integral_blocks'] = done
    return info


def determinant(matrix,p):
    m = np.array(matrix, dtype=np.int64) % p
    value = 1
    for i in range(len(m)):
        nonzero = np.flatnonzero(m[i:,i])
        assert len(nonzero)
        j = i + int(nonzero[0])
        if j != i:
            m[[i,j]] = m[[j,i]]
            value = -value
        pivot = int(m[i,i])
        value = value*pivot % p
        scale = m[i+1:,i] * pow(pivot,-1,p) % p
        m[i+1:,i:] = (m[i+1:,i:] - scale[:,None]*m[i,i:]) % p
    return value


def actual_minors():
    vals = {}
    for p, wanted in [(1009,[62,660]),(65537,[64855,22490])]:
        receipt = read(A_WORK / f'A0019-minor-replay-{p}.json')
        rows = []
        for typ in ('curvature-span','forms-extend'):
            source = A_WORK / f'A0019-{typ}-{p}.npz'
            known = receipt['receipts'][source.name]
            assert digest(source) == known['sha256']
            with np.load(source, allow_pickle=False) as arc:
                m = arc['matrix']
                rp = arc['pivot_rows']
                cp = arc['pivot_columns'] if typ == 'curvature-span' else np.arange(len(rp))
                assert len(rp) == len(cp) == 262
                assert all(int(m[i,j]) % p == x for i,j,x in known['checks'])
                d = determinant(m[np.ix_(rp,cp)],p)
            assert d == known['determinant']
            rows.append(d)
        assert rows == wanted
        vals[str(p)] = rows
    return vals


def manifest_check():
    if not MANIFEST.is_file():
        return None
    names = set()
    for line in MANIFEST.read_text(encoding='utf-8').splitlines():
        checksum,name = line.split('  ',1)
        assert name not in names and digest((WORK / name).resolve()) == checksum, name
        names.add(name)
    assert len(names) >= 165
    print('Verified',len(names),'sealed files',flush=True)
    return [len(names),digest(MANIFEST)]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--full', action='store_true')
    parser.add_argument('--integral', action='store_true')
    parser.add_argument('--sample', action='store_true')
    parser.add_argument('--ranks-only', action='store_true')
    parser.add_argument('--record', action='store_true')
    args = parser.parse_args()
    controls()
    info = rank_replay(args.full, args.integral, args.sample)
    if not args.ranks_only:
        for name in SMALL:
            run_test('B15_' + name + '.py', '--verify')
        info['fresh_elementary_certificates'] = list(SMALL)
        run_test('B15_scopes.py', '--verify')
        info['actual_screened_upper_minors'] = actual_minors()
        fees = read(WORK / 'B15-prices.json')
        charge = fees['raw_primary_including_derivative_parameter_by_top_SUSY_grade']
        low_fee = min(Fraction(charge[str(n)]['seconds_exact_at_tariffs']) for n in range(7,11))
        info['exact_rational_tariff_floor'] = str(low_fee)
        info['exact_ratio_to_A19_graph_forecast'] = str(low_fee / Fraction(fees['A19_forecast_exact_decimal']))
    manifest = manifest_check()
    if args.record:
        controls()
        suffix = ('-full' if args.full else '') + ('-integral' if args.integral else '-sample' if args.sample else '')
        dest = WORK / ('B15-verification' + suffix + '.json')
        raw = (json.dumps(info, indent=2, sort_keys=True) + '\n').encode()
        if dest.exists():
            assert dest.read_bytes() == raw, dest
        else:
            with dest.open('xb') as stream:
                stream.write(raw)
    print(json.dumps({'total_raw_floor':info['total_raw_lower_bound'], 'modular_blocks_recomputed':
          len(info.get('fresh_modular_blocks', [])), 'passed':True, 'manifest':manifest}), flush=True)


if __name__ == '__main__':
    main()
