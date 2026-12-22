"""Track D, INSTR-D-0005 (D5.1): light replay of the [P1P1] numerator generation (device-sized). For a stored case file
d5_numer_p1p1_<case>.json, evaluate the numerator of chosen graphs with the fast evaluator mod a fresh prime (not used in
generation or verification) at fresh random points and compare with the stored exact polynomial (Gram map c11 = s^2,
c12 = s t1, c22 = t1^2 + t2^2).  Run: python3 -B d5_spot.py CASE [graph keys...]   (default: x|y and C|C|(2, 1))"""
import sys, json, numpy as np
exec(open('d5_core.py').read())
PF = 1048357                 # = 1 mod 4, not a generation or verification prime
case = sys.argv[1]; keys = sys.argv[2:] or ['x|y|None', 'C|C|(2, 1)']
d = json.load(open(f'd5_numer_p1p1_{case}.json'))
allg = {'%s|%s|%s' % g: g for g in graphs()}
H, msign = case_H2(case); G = Grav(PF, H, msign); rng = np.random.default_rng(4242); ok = True
for key in keys:
    if key not in d['graphs']: print(key, 'not in this case file'); continue
    test = rng.integers(-5, 6, (6, NV)); direct = fast_p1p1(G, allg[key], test); poly = d['graphs'][key]['poly']
    good = True
    for row, dv in zip(test, direct):
        u1, u2, x11, x12, x21, x22, s, t1, t2 = [int(z) for z in row]
        vv = (u1, u2, x11, x12, x21, x22, s*s, s*t1, t1*t1 + t2*t2); v = 0
        for m, c in poly:
            t = int(c)
            for xi, ei in zip(vv, m):
                if ei: t *= xi**ei
            v += t
        good &= (v - int(dv)) % PF == 0
    ok &= good; print(case, key, 'agree at 6 fresh points mod', PF, ':', good, flush=True)
print('ALL AGREE' if ok else 'MISMATCH')
