"""Track D, INSTR-D-0005 (copy of d4_table.py; file prefix as first argument): collect the assembled results into the markdown table of REPORT-D-0004.
Reads d4_assemble_<case>_S.json, d4_assemble_<case>_Q_1o7.json, d4_limits_<case>.json (and d4_qscan_<case>.json if present).
Run: python3 -B d7_table.py PREFIX CASE... > table.md   (PREFIX d5 or d5g; CASE e.g. p1p1_gauge1, gaugeH)"""
import json, os, sys
from fractions import Fraction

NEST, FACT = '(0, 1, 0, 0, 3, 0, -1)', '(0, 0, 2, 0, 4, -2, 0)'

def ser(s):
    v = eval(s, {'Fraction': Fraction}) if s.startswith('[') else [Fraction(s)]
    return v

def lead(tot):
    """leading nonzero order of the class series, e.g. 'O(eps^1)' or 'O(1)'"""
    if not tot: return '0'
    out = []
    for cls, nm in ((NEST, 'nest'), (FACT, 'fact')):
        if cls in tot:
            v = ser(tot[cls]); k = next(i for i, x in enumerate(v) if x != 0)
            out.append(f'{nm}: {"O(1)" if k == 0 else f"O(ε^{k})"}')
    return '; '.join(out)

rows = ['| case | scheme | Σ series (classes, through ε³) | Σ at ε = 1/7 | ε → 0 limit | 40-point scan |',
        '|---|---|---|---|---|---|']
PFX = sys.argv[1]
for case in sys.argv[2:]:
    S = json.load(open(f'{PFX}_assemble_{case}_S.json'))['totals']
    Q = json.load(open(f'{PFX}_assemble_{case}_Q_1o7.json'))['totals']
    L = json.load(open(f'{PFX}_limits_{case}.json'))
    qs = json.load(open(f'{PFX}_qscan_{case}.json')) if os.path.exists(f'{PFX}_qscan_{case}.json') else None
    for sch in ('plane2', 'plane10', 'ambient', 'regmut'):
        s = "0 through ε³" if not S[sch] else 'nonzero; ' + lead(S[sch])
        q = '0' if not Q[sch] else 'nest ' + Q[sch].get(NEST, '0') + '; fact ' + Q[sch].get(FACT, '0')
        lim = L[sch].replace('**', '^').replace('*pi', 'π').replace('EulerGamma', 'γ_E').replace('*', '·').replace('epsilon', 'ε')
        if L[sch] not in ('0',) and 'oo' not in L[sch] and 'epsilon' not in L[sch]: lim += ' (finite)'
        if 'epsilon' in L[sch]: lim = '**pole**: ' + lim
        sc = ''
        if qs is not None:
            if sch.startswith('plane'): sc = '0 at all 40' if qs['plane_zero_at_all_points'] else '**nonzero**'
            else:
                r = [f"{k.split(':')[1] == NEST and 'nest' or 'fact'} [{v['deg_num']}/{v['deg_den']}]" for k, v in qs['reconstructed'].items() if k.startswith(sch)]
                sc = 'Thiele ' + ', '.join(r)
        rows.append(f'| {case} | {sch} | {s} | {q} | {lim} | {sc} |')
print('\n'.join(rows))
