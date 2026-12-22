"""Track D, INSTR-D-0006 (D6.1): light replay of the [P1P2] numerator generation (device-sized). For a stored case file
d6_numer_<piece>_<case>.json, evaluate chosen graphs mod a fresh prime (not used in generation or verification) at fresh
random D5-style points with BOTH the tau-space evaluator (d6_fast.fast_p1p2_tau, compiled kernel) and the independent numpy
evaluator (d5_core.fast_p1p2), and compare with the stored exact polynomial (Gram map c11 = s^2, c12 = s t1, c22 = t1^2 + t2^2).
Run: python3 -B d6_spot.py PIECE CASE [graph keys...]   (default: x|y and C|C|(2, 1))"""
import sys, json, numpy as np
import d6_fast as F
NS = F.__dict__
PF = 1048357                 # = 1 mod 4, not a generation or verification prime
piece, case = sys.argv[1], sys.argv[2]; keys = sys.argv[3:] or ['x|y|None', 'C|C|(2, 1)']
EV = {'p1p2': (F.fast_p1p2_tau, NS['fast_p1p2']), 'p1p1': (F.fast_p1p1_tau, NS['fast_p1p1'])}[piece]
d = json.load(open(f'd6_numer_{piece}_{case}.json'))
allg = {'%s|%s|%s' % g: g for g in NS['graphs']()}
H, msign = NS['case_H2'](case); G = NS['Grav'](PF, H, msign); rng = np.random.default_rng(4343); ok = True
for key in keys:
    if key not in d['graphs']: print(key, 'not in this case file'); continue
    test = rng.integers(-5, 6, (4, 9)); test[:, 6] = np.where(test[:, 6] == 0, 1, test[:, 6])
    d1 = EV[0](G, allg[key], test); d2 = EV[1](G, allg[key], test); poly = d['graphs'][key]['poly']
    good = bool(np.array_equal(np.mod(d1, PF), np.mod(d2, PF)))
    for row, dv in zip(test, d1):
        u1, u2, x11, x12, x21, x22, s, t1, t2 = [int(z) for z in row]
        vv = (u1, u2, x11, x12, x21, x22, s*s, s*t1, t1*t1 + t2*t2); v = 0
        for m, c in poly:
            t = int(c)
            for xi, ei in zip(vv, m):
                if ei: t *= xi**ei
            v += t
        good &= (v - int(dv)) % PF == 0
    ok &= good; print(piece, case, key, 'tau == numpy == stored polynomial at 4 fresh points mod', PF, ':', good, flush=True)
print('ALL AGREE' if ok else 'MISMATCH')
