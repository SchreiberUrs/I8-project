"""C12.1 check (track C): is the pinned contour density a double Laurent series in (t, tbar) near (0, 0)?
The s-orders of C0012_sorders / C0012_defect_sorders / C0012_e3orders are measured at fixed generic t0.  They equal the
orders b of the double expansion sum g_ab t^a tbar^b iff no denominator mixes t and s (e.g. 1/(t - c s), which would make
the density non-Laurent at the apex).  Test: the reduced s-denominator D(s) of g(t0, s) must not depend on t0
(a mixed factor puts a root at s = t0/c).  Reported: D(s) (normalized, lowest nonzero coefficient 1) for each t0, and equality."""
import os as _os, sys, json, time
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
_os.environ.setdefault('PIN', '1')
_os.environ.setdefault('A6', '0,1,2,3,4,5')
import numpy as np
from C0004_bghost import P, inv
from C0011_contour import nullspace


def ratfit_full(xs, ys, nchk=3):
    """as C0011_contour.ratfit, also returning the reduced N, D (normalized: lowest nonzero D coefficient = 1)."""
    n = len(xs) - nchk
    ev = lambda cs, x: sum(c * pow(x, k, P) for k, c in enumerate(cs)) % P
    for tot in range(0, n - 1):
        for dd in range(0, tot + 1):
            dn = tot - dd
            rows = [[pow(x, k, P) for k in range(dn + 1)] + [(-y * pow(x, k, P)) % P for k in range(dd + 1)]
                    for x, y in zip(xs[:n], ys[:n])]
            ns = nullspace(rows, dn + dd + 2)
            if not ns:
                continue
            v = ns[0]
            Nc, Dc = [int(c) for c in v[:dn + 1]], [int(c) for c in v[dn + 1:]]
            if not any(Dc):
                continue
            if all(ev(Nc, x) == y * ev(Dc, x) % P for x, y in zip(xs[n:], ys[n:])) and all(ev(Dc, x) for x in xs):
                oN = next(k for k, c in enumerate(Nc) if c)
                oD = next(k for k, c in enumerate(Dc) if c)
                z = inv(Dc[oD])
                return dict(degN=dn, degD=dd, order_at_0=oN - oD, N=[c * z % P for c in Nc], D=[c * z % P for c in Dc])
    return dict(fit=None)


def compare(fits):
    Ds = [tuple(f['D']) for f in fits.values() if 'D' in f]
    return len(Ds) == len(fits) and len(set(Ds)) == 1


if __name__ == '__main__':
    t00 = time.time()
    ss = list(range(1, int(_os.environ.get('NSV', '22')) + 1))
    T0S = tuple(int(x) for x in _os.environ.get('T0S', '5,7').split(','))
    out = dict(prime=P, s_values=ss, t0s=T0S, sectors={})
    which = _os.environ.get('SECTORS', 'm4,E1,E2').split(',')
    for sec in which:
        fits = {}
        if sec == 'E3':          # values from the E3 JSON(s) given as argv
            for fn in sys.argv[2:]:
                d = json.load(open(fn))
                for k, vals in d['fits'].items():
                    if k.endswith('_values'):
                        fits[k[:-7]] = ratfit_full(d['s_values'], vals)
        elif sec in ('S1', 'S2', 'S3'):   # surplus defect families (generic defect rows), as C0012_defect_sorders; run last
            from C0012_defect_sorders import value as dvalue
            for t0 in T0S:
                fits['t%d' % t0] = ratfit_full(ss, [int(dvalue((sec,), s, t0)) for s in ss])
        else:
            from C0012_sorders import value
            rng = np.random.default_rng(4321)
            u = {j: rng.integers(0, P, 32) for j in range(5)}
            for t0 in T0S:
                fits['t%d' % t0] = ratfit_full(ss, [int(value(sec, s, t0, u)) for s in ss])
        out['sectors'][sec] = dict(fits=fits, D_independent_of_t0=compare(fits))
        print(sec, {k: (f.get('order_at_0'), f.get('degD')) for k, f in fits.items()}, 'D same:', compare(fits),
              round(time.time() - t00, 1), flush=True)
    json.dump(out, open('C0012-denoms%s.json' % _os.environ.get('OUTSUF', ''), 'w'), indent=1)
