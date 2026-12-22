"""Track D, INSTR-D-0007: light replay of the [P2P2] numerators (device-sized). For d7_numer_p2p2_<case>.json, evaluate chosen
graphs mod a fresh prime (not used in generation or verification) at fresh random D5-style points with the fused evaluator and
with the reference evaluator d6_p2p2 (= brute force), and compare both with the stored exact polynomial
(Gram map c11 = s^2, c12 = s t1, c22 = t1^2 + t2^2).  Run: python3 -B d7_spot.py CASE [graph keys...]"""
import sys, json, numpy as np
import d7_p2p2 as D, d6_p2p2 as Q
NS = D.NS
PF = 1048357
case = sys.argv[1]; keys = sys.argv[2:] or ['x|y|None', 'A|B|None']
d = json.load(open(f'd7_numer_p2p2_{case}.json'))
allg = {'%s|%s|%s' % g: g for g in NS['graphs']()}
H, msign = NS['case_H2'](case); G = NS['Grav'](PF, H, msign); rng = np.random.default_rng(4545); ok = True
for key in keys:
    test = rng.integers(-5, 6, (2, 9)); test[:, 6] = np.where(test[:, 6] == 0, 1, test[:, 6])
    d1 = D.fast_p2p2_fused(G, allg[key], test); d2 = Q.fast_p2p2_tau(G, allg[key], test); poly = d['graphs'][key]['poly']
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
    ok &= good; print('p2p2', case, key, 'fused == reference == stored polynomial at 2 fresh points mod', PF, ':', good, flush=True)
print('ALL AGREE' if ok else 'MISMATCH')
