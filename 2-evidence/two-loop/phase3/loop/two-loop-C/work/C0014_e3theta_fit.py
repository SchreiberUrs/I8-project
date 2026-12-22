"""C14.3 (copy of C0013_e3theta_fit.py; output name via OUTFIT). C13.2 (track C): s-order of the E3Theta values with fewer s-points, using the s-denominator of a cheap probe.

All chain values on the pinned contour share the slot basis K(s) and F(s), so their reduced s-denominators divide a common
one.  The single-pattern probe (PATSUB=0, 30 s-points, rational reconstruction) gives D(s).  For the full E3Theta values
G(s_i), N(s_i) = G(s_i) D(s_i) must then be a POLYNOMIAL in s: interpolate on n - nchk points, verify on nchk points.
If verified, ord_0 G = ord_0 N - ord_0 D.  If no polynomial of degree <= n - nchk - 1 verifies, the full sum has a
denominator factor outside D (reported; then the plain rational fit needs more points).
Also runs the plain rational reconstruction (C0012_denoms.ratfit_full) when enough points exist.
"""
import os as _os, sys, json
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
from C0004_bghost import P, inv
from C0012_denoms import ratfit_full


def ev(cs, x):
    return sum(c * pow(x, k, P) for k, c in enumerate(cs)) % P


def interp(xs, ys):
    """Newton interpolation mod P -> coefficient list (degree len-1)."""
    n = len(xs)
    coef = list(ys)
    for j in range(1, n):
        for i in range(n - 1, j - 1, -1):
            coef[i] = (coef[i] - coef[i - 1]) * inv(xs[i] - xs[i - j]) % P
    poly = [0] * n
    for i in range(n - 1, -1, -1):          # Horner on Newton form
        new = [0] * n
        for k in range(n - 1):
            new[k + 1] = (new[k + 1] + poly[k]) % P
            new[k] = (new[k] - xs[i] * poly[k]) % P
        new[0] = (new[0] + coef[i]) % P
        poly = new
    return poly


def polyfit_order(xs, ys, nchk=3):
    n = len(xs) - nchk
    for d in range(0, n):
        cs = interp(xs[:d + 1], ys[:d + 1])
        if all(ev(cs, x) == y for x, y in zip(xs[d + 1:], ys[d + 1:])):
            o = next((k for k, c in enumerate(cs) if c), None)
            return dict(degree=d, order_at_0=o, verified_on=len(xs) - d - 1)
    return dict(fit=None)


if __name__ == '__main__':
    probe = json.load(open(sys.argv[1]))
    pv = {int(k): v for k, v in probe['values'].items()}
    ps = sorted(pv)
    D = ratfit_full(ps, [pv[s] for s in ps])
    print('probe (one pattern):', {k: D.get(k) for k in ('degN', 'degD', 'order_at_0')}, 'points', len(ps))
    vals = {}
    for fn in sys.argv[2:]:
        d = json.load(open(fn))
        vals.update({int(k): v for k, v in d['values'].items()})
    ss = sorted(vals)
    out = dict(prime=P, probe=dict(npoints=len(ps), degN=D.get('degN'), degD=D.get('degD'), order=D.get('order_at_0')),
               npoints=len(ss), s_values=ss)
    if 'D' in D:
        Dc = D['D']
        oD = next(k for k, c in enumerate(Dc) if c)
        Ns = [vals[s] * ev(Dc, s) % P for s in ss]
        f = polyfit_order(ss, Ns)
        if 'order_at_0' in f and f['order_at_0'] is not None:
            f['flat_order_of_G'] = f['order_at_0'] - oD
            f['coordinate_order_of_G'] = f['flat_order_of_G'] + 6
        out['with_probe_denominator'] = f
        print('full E3Theta via probe denominator:', f)
    r = ratfit_full(ss, [vals[s] for s in ss]) if len(ss) >= 8 else dict(fit='too few points')
    out['plain_ratfit'] = {k: r.get(k) for k in ('degN', 'degD', 'order_at_0', 'fit')}
    print('plain ratfit:', out['plain_ratfit'])
    json.dump(out, open(_os.environ.get('OUTFIT', 'C0014-e3theta-fit-t7.json'), 'w'), indent=1)
