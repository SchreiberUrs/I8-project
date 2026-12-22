"""G4a audit: independent checks for B9.1-B9.2 (absolute nine-plane class).

Own code; read-only inputs. Python >= 3.10 (numpy only for the matrix load).
Usage: python3 -I g4a_b9_checks.py <I8-workspace root> <out.json>
  (1) determinant mod 65537 of the strategy audit's independently assembled 262x262 plane-boundary matrix;
  (2) the sixteen-radius filter: exact weights, constant moment 1, all fifteen other moments 0; stored weights;
  (3) the four-radius NS-reflection weights; (4) 2 zeta(3)/189 = (8/8505)/(4/45) zeta(3);
  (5) the union of radius powers from the stated lower shapes and pencil exponents;
  (6) the six-state products (3/131072) h O2 d_g (to compare with B's genus-2/3 numbers).
"""
import sys, json, gzip, hashlib
from fractions import Fraction as F
from pathlib import Path
ROOT = Path(sys.argv[1]); OUT = Path(sys.argv[2]); res = {'inputs': {}}
def h(p): res['inputs'][str(p.relative_to(ROOT))] = hashlib.sha256(p.read_bytes()).hexdigest()

def det_mod(M, p):
    M = [[x % p for x in r] for r in M]; n = len(M); d = 1
    for j in range(n):
        piv = next((i for i in range(j, n) if M[i][j]), None)
        if piv is None: return 0
        if piv != j: M[j], M[piv] = M[piv], M[j]; d = -d
        d = d * M[j][j] % p; inv = pow(M[j][j], -1, p)
        for i in range(j + 1, n):
            if M[i][j]:
                f = M[i][j] * inv % p; Mi = M[i]; Mj = M[j]
                M[i] = [(a - f * b) % p for a, b in zip(Mi, Mj)]
    return d % p

# (1)
pf = ROOT / 'work/audit-two-loop-strategy/audit-plane-span.json.gz'; h(pf)
A = json.load(gzip.open(pf))['matrix_mod_65537']
res['plane_span'] = dict(shape=[len(A), len(A[0])], det_mod_65537=det_mod(A, 65537))
# (2)
rf = ROOT / 'loop/two-loop-B/work/B9-radius-filter.json'; h(rf); R = json.loads(rf.read_bytes())
P = [-54, -52, -50, -34, -32, -30, -6, -4, -2, 6, 8, 14, 26, 28, 34]
q = F(17, 16)
poly = [F(1)]                       # coefficients of S^j
for s in P:
    c = q ** s; den = 1 - c
    new = [F(0)] * (len(poly) + 1)
    for j, a in enumerate(poly):
        new[j + 1] += a / den; new[j] += -c * a / den
    poly = new
radii = [2 * q ** j for j in range(16)]
mom = {s: sum(w * r ** s for w, r in zip(poly, radii)) for s in [0] + P}
res['radius_filter'] = dict(n_weights=len(poly), constant_moment=str(mom[0]),
    other_moments_zero=all(mom[s] == 0 for s in P),
    radii_match_stored=[str(r) for r in radii] == R['universal']['radii'])
if 'weights' in R['universal']:
    res['radius_filter']['weights_match_stored'] = [str(w) for w in poly] == R['universal']['weights']
res['radius_filter']['stored_powers'] = R['universal']['powers']
# (3)
ns = R['with_NS_reflection']; w = [F(x) for x in ns['weights']]; rr = [F(x) for x in ns['radii']]
res['ns_reflection'] = {str(s): str(sum(a * r ** s for a, r in zip(w, rr))) for s in ns['powers']}
# (4)
res['zeta3_ratio'] = str(F(8, 8505) / F(4, 45))
# (5) union of powers: products (6,1)x(12,2) and (6,0)x(12,3)
g1 = {0, -2}; g2 = {0, -2, -4} | {-52, -32, 8, 28}; g0 = {0}; g3 = {0, -6} | {-50, -30, 14, 34}
U = sorted(({a + b for a in g1 for b in g2} | {a + b for a in g0 for b in g3}) - {0})
res['power_union'] = dict(union=U, equals_list=(U == sorted(P)))
# (6)
hh = 9**4 * 15**4; O2 = -6 * 47781576
res['six_state_products'] = dict(g2_over_pi4=str(F(3, 131072) * hh * O2 * F(-1, 135)),
                                 g3_over_pi6=str(F(3, 131072) * hh * O2 * F(1, 14175)),
                                 B_g2=str(F(1219454416688625, 64)), B_g3=str(F(9032995679175, 224)))
OUT.write_text(json.dumps(res, indent=1)); print(json.dumps({k: v for k, v in res.items() if k != 'inputs'}, indent=1))
