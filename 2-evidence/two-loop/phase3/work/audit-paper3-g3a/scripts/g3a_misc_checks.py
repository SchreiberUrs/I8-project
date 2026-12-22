#!/usr/bin/env python3
"""Auditor's small exact checks (audit-paper3-g3a) on items quoted in paper 3 sections 4.3/4.4 and the appendices.
M1 residues of 160875*A from the released exact integer A (copied A2-EXACT-RECEIPT.json), sign, digits, hash
M2 CHI9 size arithmetic 184+941+1106+2+1=2234, 340+418+3+1=762, 2234-762=1472 (= 2231-761+2)
M3 two-loop pole polynomial in (sigma2^3, (stu)^2) and in (sigma2^3, sigma3^2) with sigma3=s^3+t^3+u^3
M4 48*5791500, 2^8*48*5791500, 160875*442368, 160875*950 mod 1009
"""
import json, sys, hashlib
from fractions import Fraction as Fr
import sympy as sp
HERE = sys.argv[1] if len(sys.argv) > 1 else '.'
res = {}
r = json.load(open(HERE + '/replays/gateA2/A2-EXACT-RECEIPT.json'))
A = int(r['source_integer'])
assert hashlib.sha256(str(A).encode()).hexdigest() == 'c406634df10698e96a124fabbbd43597836eec2ec05fb922325782b814a839b1'
assert A < 0 and len(str(-A)) == 1328 and A % 1009 == 950
res['M1'] = {'residues_160875A': [(160875*A) % p for p in (1009, 1013, 65537)], 'A_mod_1009': A % 1009,
             'digits': 1328, 'negative': True}
assert res['M1']['residues_160875A'] == [38, 454, 50582]
assert 184+941+1106 == 2231 and 2231+2+1 == 2234 and 340+418+3 == 761 and 761+1 == 762 and 2234-762 == 1472 == 2231-761+2
res['M2'] = {'target': 2234, 'attainable_lower': 762, 'remaining_upper': 1472}
s, t = sp.symbols('s t'); u = -s-t
pol = sp.expand(438*(s**6+t**6+u**6) - 53*s**2*t**2*u**2)
sig2 = s**2+t**2+u**2; stu = s*t*u; sig3 = s**3+t**3+u**3
a, b = sp.symbols('a b')
sol1 = sp.solve(sp.Poly(sp.expand(a*sig2**3 + b*stu**2) - pol, s, t).coeffs(), [a, b])
sol2 = sp.solve(sp.Poly(sp.expand(a*sig2**3 + b*sig3**2) - pol, s, t).coeffs(), [a, b])
res['M3'] = {'(sigma2^3,(stu)^2)': [str(sol1[a]), str(sol1[b])], '(sigma2^3,(s^3+t^3+u^3)^2)': [str(sol2[a]), str(sol2[b])]}
assert sol1[a] == sp.Rational(219, 2) and sol1[b] == 1261 and sol2[b] == sp.Rational(1261, 9)
assert 48*5791500 == 277992000 and 2**8*48*5791500 == 71165952000 == 160875*442368 and (160875*950) % 1009 == 38
res['M4'] = True
print(json.dumps(res, indent=1))
if '--out' in sys.argv:
    open(sys.argv[sys.argv.index('--out')+1], 'w').write(json.dumps(res, indent=1) + '\n')
