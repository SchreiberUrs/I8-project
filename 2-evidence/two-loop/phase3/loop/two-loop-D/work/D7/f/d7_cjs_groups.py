"""Track D, INSTR-D-0007: group poles (eps^-1 coefficients) of the CJS combination 144 (S11 - S12 + S22), gauge1, from the exact
per-group breakdowns of the three pieces (d5_breakdown_p1p1, d6_breakdown_p1p2, d7_breakdown_p2p2).  Run: python3 -B d7_cjs_groups.py"""
import json, sympy as sp
b = {n: json.load(open(f))['groups'] for n, f in [('11', 'd5_breakdown_p1p1_gauge1.json'), ('12', 'd6_breakdown_p1p2_gauge1.json'), ('22', 'd7_breakdown_p2p2_gauge1.json')]}
out = {}
for sch in ['plane2', 'plane10', 'ambient', 'regmut']:
    row = {}
    for gname in ['sunset', 'nested', 'same-line', 'kite']:
        pole = 144*(sp.sympify(b['11'][sch][gname]['pole']) - sp.sympify(b['12'][sch][gname]['pole']) + sp.sympify(b['22'][sch][gname]['pole']))
        row[gname] = str(sp.nsimplify(pole))
    tot = sp.nsimplify(sum(sp.sympify(v) for v in row.values()))
    out[sch] = dict(groups=row, total=str(tot))
    print(sch, {k: '%.4g' % float(sp.sympify(v)) for k, v in row.items()}, 'sum of group poles:', tot, flush=True)
json.dump(out, open('d7_cjs_groups_gauge1.json', 'w'), sort_keys=True)
