"""G2.5 independent re-assembly of the ten seven-field reads over Q.

Written by the G2 auditor (19 Nov 2026).  Pure Python (fractions only); no code
from the loop tracks or the strategy audit is imported.  Inputs are byte copies
in ../inputs (hashes in ../inputs.sha256).  For each read the archived rational
root/attachment values are summed, the angular Taylor coefficient is extracted
by solving the Vandermonde system with exact rationals, the documented outer
walls are added, and the 3210 coefficients are recovered from the four flag
evaluations.  The result is compared with A0011-nine.json, the strategy-audit F
row, and the paper-3 Theorem (thm:fill).
Usage:  python3 -I -B g25_assemble.py  [inputs-dir]
"""
import json, sys, hashlib
from fractions import Fraction as Q
from pathlib import Path
from collections import defaultdict

IN = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parents[1] / 'inputs'
def rd(n): return json.loads((IN / n).read_bytes())
P = 65537
def mod(x): x = Q(x); return x.numerator * pow(x.denominator, -1, P) % P

def solve(M, B):
    """Exact Gauss-Jordan: return X with M X = B (M square, invertible)."""
    n = len(M); A = [[Q(v) for v in M[i]] + [Q(v) for v in B[i]] for i in range(n)]
    for c in range(n):
        piv = next(r for r in range(c, n) if A[r][c] != 0)
        A[c], A[piv] = A[piv], A[c]
        z = A[c][c]; A[c] = [v / z for v in A[c]]
        for r in range(n):
            if r != c and A[r][c] != 0:
                f = A[r][c]; A[r] = [a - f * b for a, b in zip(A[r], A[c])]
    return [row[n:] for row in A]

def det(M):
    A = [[Q(v) for v in r] for r in M]; n = len(A); d = Q(1)
    for c in range(n):
        piv = next((r for r in range(c, n) if A[r][c] != 0), None)
        if piv is None: return Q(0)
        if piv != c: A[c], A[piv] = A[piv], A[c]; d = -d
        d *= A[c][c]
        for r in range(c + 1, n):
            f = A[r][c] / A[c][c]
            if f: A[r] = [a - f * b for a, b in zip(A[r], A[c])]
    return d

def rank(M):
    A = [[Q(v) for v in r] for r in M]; rk = 0; ncol = len(A[0]) if A else 0
    for c in range(ncol):
        piv = next((r for r in range(rk, len(A)) if A[r][c] != 0), None)
        if piv is None: continue
        A[rk], A[piv] = A[piv], A[rk]
        for r in range(len(A)):
            if r != rk and A[r][c] != 0:
                f = A[r][c] / A[rk][c]; A[r] = [a - f * b for a, b in zip(A[r], A[rk])]
        rk += 1
    return rk

def taylor_coeff(samples, powers, want):
    """samples: {t: vector}; model f(t)=sum_i c_i t^powers[i]; return c for power `want`."""
    ts = sorted(samples); assert len(ts) == len(powers), (len(ts), powers)
    M = [[Q(t) ** p for p in powers] for t in ts]
    C = solve(M, [samples[t] for t in ts])
    return C[powers.index(want)]

def vadd(a, b): return [x + y for x, y in zip(a, b)]

out = {}
# ---------------- 3330 (A10): 54 rational attachments, 540 inner partitions ----------------
con = rd('A0010-3330-rational-contacts-0.json')['values']
pol = rd('A0010-3330-rational-poles-0.json')['values']
ref = rd('A0010-3330-reference-0.json'); absw = rd('A0010-absolute.json')
assert len(con) == len(pol) == 54
tot = [Q(0)] * 10      # [GX polynomial, GX inner exchange, h0..h7]
for j in range(3, 7):
    smp = defaultdict(lambda: [Q(0)] * 10)
    for key, rec in con.items():
        jj, t, i = map(int, key.split('-'))
        if jj != j: continue
        a = list(map(Q, rec['values'])); parts = list(map(Q, pol[key]['parts']))
        assert len(parts) == 10 and sum(parts) == Q(pol[key]['total'])
        smp[t] = vadd(smp[t], [a[0], sum(parts)] + a[1:])
    # mark 3 (low leg): even quartic coefficient t^4; marks 4..6: odd, coefficient of t^1
    if j == 3:
        powers = [0, 2, 4][:len(smp)]; c = taylor_coeff(smp, powers, 4)
    else:
        powers = [1, 3, 5][:len(smp)]; c = taylor_coeff(smp, powers, 1)
    tot = vadd(tot, c)
a_, b_ = ref['flag'][0]; norm = Q(-b_) * a_ * (b_ - a_)
tot = [x / norm for x in tot]
wall3330 = Q(absw['oriented_normalized_wall'])
row3330 = tot[2:] + [tot[0] + tot[1] + wall3330]
out['3330'] = dict(poly=str(tot[0]), inner=str(tot[1]), wall=str(wall3330), row=list(map(str, row3330)))

# ---------------- 3210 (A10/A11): three ordinary flags + collision functional ----------------
def inv4(r):
    cp = lambda v: (-v[1], v[0], v[1] - v[0])
    D, _, A, B = map(cp, r)
    k = lambda *xs: sum(__import__('math').prod(col) for col in zip(*xs))
    return [k(A, D) * k(B, B) * k(D, D), k(A, B) * k(B, D) * k(D, D), k(A, D) * k(B, D) ** 2, k(A, B, B) * k(D, D, D)]
obs, flagsI = [], []
for fi in (4, 0, 1):
    z = rd(f'A0011-3210-ordinary-{fi}.json'); vals = z['values']; assert len(vals) == 60
    whole = [Q(0)] * 10   # [GX poly, h0..h7, inner]
    for j, k in zip(range(3, 7), (4, 1, 2, 3)):
        par = k % 2; smp = defaultdict(lambda: [Q(0)] * 10)
        for key, r in vals.items():
            jj, t, i = map(int, key.split('-'))
            if jj != j: continue
            assert len(r['contact']) == 9
            smp[t] = vadd(smp[t], list(map(Q, r['contact'])) + [sum(Q(x) for col in r['inner'] for x in col)])
        n = len(smp); assert n == 3 - par
        powers = [par + 2 * i for i in range(n)]
        whole = vadd(whole, taylor_coeff(smp, powers, k))
    wall = 4284 * inv4(z['flag'])[3]
    obs.append(whole[1:9] + [whole[0] + whole[9] + wall]); flagsI.append(inv4(z['flag']))
coll = rd('A0010-collision-sum.json'); assert coll['order'][0] == 'fixed GX'
ff = list(map(Q, coll['functional']))
BASE = ((1, 3), (1, 4), (5, -3), (1, 3))
assert inv4(BASE) == [-3920, -3920, -3920, 0]
obs.append([-3920 * x for x in ff[1:] + ff[:1]]); flagsI.append(inv4(BASE))
d4 = det(flagsI); assert d4 == -2796970176000, d4
coef3210 = solve(flagsI, obs)
out['3210'] = dict(flag_det=str(d4), collision_regular=coll['raw_regular'][0], collision_inner=coll['raw_ordered_inner'],
                   rows=[list(map(str, r)) for r in coef3210])

# ---------------- 3111, 3321 (B6) ----------------
def brows(group):
    roots = dict(rd(f'B6-{group}-rational-dual-0.json')['values'])
    poles = rd(f'B6-{group}-Q-poles-0.json')['values']; reads = rd(f'B6-{group}-rational-reads-0.json')
    norm = Q(reads['normalization'])
    if group == '3111':
        peer = rd('B6-3111-rational-dual-peer-0.json')['values']
        for k, v in peer.items():
            if k in roots: assert roots[k]['v'] == v['v']
            roots[k] = v
        degrees = (3, 1, 3, 3); wall = (Q(0), Q(0))
        assert len(rd('B6-3111-wall.json')['excluded']) == 35
    else:
        wc = rd('B6-3321-wall-correction.json')['flags'][0]; assert Q(wc['C']) == norm
        degrees = (3, 1, 1, 2); wall = tuple(sum(Q(x) for x in col) / norm for col in zip(*wc['by_hard']))
    assert set(roots) == set(poles)
    res = []
    for o in range(2):
        acc = [Q(0)] * 10   # [h0..h7, GX poly, GX inner]
        for j, k in zip(range(3, 7), degrees):
            par = k % 2; smp = defaultdict(lambda: [Q(0)] * 10)
            for key, rec in roots.items():
                jj, t, s = map(int, key.split('/'))
                if jj != j: continue
                c = [sum(Q(x) for x in col) for col in zip(*rec['v'][o])]
                p = sum(Q(x) for x in poles[key]['values'][o])
                smp[t] = vadd(smp[t], c + [p])
            # parity-reduced fit: f(t) = t^par * g(t^2); coefficient of t^k
            n = len(smp); powers = [par + 2 * i for i in range(n)]
            if k not in powers: raise SystemExit(f'{group}: degree {k} not reachable with {n} samples')
            acc = vadd(acc, [x / norm for x in taylor_coeff(smp, powers, k)])
        res.append(acc[:8] + [acc[8] + acc[9] + wall[o]])
    return res
b3111 = brows('3111'); b3321 = brows('3321')

rows = [row3330] + coef3210 + b3111 + b3321
names = ['3330', '3210 a', '3210 b', '3210 c', '3210 d', '3111 B0', '3111 B1', '3321 B0', '3321 B1']
arch = rd('A0011-nine.json')
match_nine = [list(map(Q, r)) for r in arch['exact_matrix']] == rows
out['nine_rows'] = {n: list(map(str, r)) for n, r in zip(names, rows)}
out['nine_rows_match_A0011_nine_json'] = match_nine

# ---------------- F: first higher read (3321 B0, raised k1) ----------------
roots = rd('audit-higher-roots.json')['roots']; assert len(roots) == 90
tot = list(map(Q, rd('A0011-low-mhv.json')['low_first_velocity_MHV'])) + [Q(0)] * 8   # [h0..h7, poly, inner]
quartic_zero = []
for mark in (4, 5, 6):
    raw = rd(f'A0011-higher-3321-k1-B0-mark{mark}.json'); assert len(raw['values']) == 30
    smp = defaultdict(lambda: [Q(0)] * 10)
    for key, v in raw['values'].items():
        ang, spec = map(int, key.split('/')); assert spec != mark
        c = list(map(Q, roots[f'{mark}/{key}']))
        assert [mod(x) for x in c] == v['contact']          # rational roots reduce to A's modular archive
        smp[ang] = vadd(smp[ang], c + [sum(map(Q, v['inner']))])
    assert len(smp) == 5
    powers = [0, 1, 2, 3, 4]
    quartic_zero.append(all(x == 0 for x in taylor_coeff(smp, powers, 4)))
    resp = taylor_coeff(smp, powers, 2 if mark == 6 else 1)
    assert [mod(x) for x in resp] == raw['projected']
    tot = vadd(tot, resp)
wallF = Q(rd('A0011-wall-audit.json')['total'])
F = tot[:8] + [tot[8] + tot[9] + wallF]
out['F'] = dict(row=list(map(str, F)), wall=str(wallF), quartic_remainders_zero=quartic_zero,
                mod_p=[mod(x) for x in F], mod_p_matches_A0011_ten=[mod(x) for x in F] == rd('A0011-ten.json')['full_first_higher'])
print(json.dumps(out, indent=1))
