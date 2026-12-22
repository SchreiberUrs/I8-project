"""Track D, INSTR-D-0005 (D5.2 copy of d4_qscan.py, d5g file names): exact scan in eps (rational points) of the assembled totals; the plane totals must vanish
at every point; the ambient and regmut class coefficients are reconstructed as exact rational functions of eps
(Thiele continued fraction; the smallest interpolant that reproduces all remaining points), which bounds the
degree of a rational function of this type; the plane totals vanish at more points than that bound.
Run: python3 -B d5g_qscan.py CASE NPTS"""
import sys, json, hashlib
from fractions import Fraction as Fr
from d5g_assemble import run
import sympy as sp
case = sys.argv[1]; npts = int(sys.argv[2])
pts = [Fr(i, 97) for i in range(1, npts + 1)]
vals = {}
for e in pts:
    res = run(case, e)
    vals[e] = {nm: tot for nm, (tot, per) in res.items()}
zero_plane = all(not vals[e]['plane2'] and not vals[e]['plane10'] for e in pts)
def thiele(xs, ys):
    """Thiele continued-fraction interpolant through all points; returns a callable (exact Fractions) or None on breakdown"""
    n = len(xs); rho = [[None]*n for _ in range(n)]
    for i in range(n): rho[i][0] = ys[i]
    for j in range(1, n):
        for i in range(n - j):
            prev2 = rho[i+1][j-2] if j >= 2 else 0
            den = rho[i][j-1] - rho[i+1][j-1]
            if den == 0: return None
            rho[i][j] = (xs[i] - xs[i+j])/den + prev2
    a = [rho[0][j] - (rho[0][j-2] if j >= 2 else 0) for j in range(n)]
    def f(x):
        v = a[n-1]
        for j in range(n - 2, -1, -1):
            if v == 0: return None
            v = a[j] + (x - xs[j])/v
        return v
    return f
def ratrec(xs, ys, hold=4):
    """smallest Thiele interpolant (k points) reproducing all held-out points; degrees (ceil((k-1)/2), floor((k-1)/2))"""
    for k in range(1, len(xs) - hold + 1):
        f = thiele(xs[:k], ys[:k])
        if f is None: continue
        if all(f(x) == y for x, y in zip(xs[k:], ys[k:])):
            return k, (k)//2, (k - 1)//2
    return None, None, None
out = {'case': case, 'points': [str(e) for e in pts], 'plane_zero_at_all_points': zero_plane, 'reconstructed': {}}
for nm in ('ambient', 'regmut'):
    classes = set().union(*[set(vals[e][nm]) for e in pts])
    for cls in classes:
        ys = [vals[e][nm].get(cls, Fr(0)) for e in pts]
        k, n, m = ratrec(pts, ys)
        out['reconstructed'][f'{nm}:{cls}'] = dict(points_needed=k, deg_num=n, deg_den=m, verified_on=len(pts) - (k or 0))
        print(nm, cls, 'Thiele points needed', k, 'degrees', n, m, 'verified on', len(pts) - (k or 0), 'further points', flush=True)
print('plane zero at all', len(pts), 'points:', zero_plane)
canon = json.dumps(out, sort_keys=True); open(f'd5g_qscan_{case}.json', 'w').write(canon)
print('result sha256:', hashlib.sha256(canon.encode()).hexdigest())
