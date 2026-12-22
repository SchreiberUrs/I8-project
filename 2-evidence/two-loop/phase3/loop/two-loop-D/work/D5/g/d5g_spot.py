"""Track D, INSTR-D-0005 (D5.2; d4_spot.py adapted to 11 loop variables): light replay of the numerator generation.  For a stored case file d4_numer_<case>.json, pick
graphs, evaluate the numerator directly (fast Clifford evaluator, mod a prime that is NOT one of the generation primes)
at fresh random integer points, and compare with the stored exact integer polynomial (spectators via the Gram map
c11 = s^2, c12 = s t1, c22 = t1^2 + t2^2).
Run: python3 -B d5g_spot.py CASE [graph keys ...]   (default: one sunset, one kite, one same-line C graph)"""
import sys, json, numpy as np
src = open('d5g_fast.py').read().rsplit("if __name__ == '__main__':", 1)[0]
exec(src)
P4 = 1048433                    # = 1 mod 4 (needs sqrt(-1)); not a generation or verification prime
case = sys.argv[1]
keys = sys.argv[2:] or ['x|y|None', 'A|B|None', 'C|C|(2, 1)']
d = json.load(open(f'd5g_numer_{case}.json'))
graphs_all = {'%s|%s|%s' % g: g for g in graphs()}
H, msign = case_H2(case); Fp = Fast(P4, H, msign)
rng = np.random.default_rng(2026)
ok = True
for key in keys:
    if key not in d['graphs']: print(key, 'not in this case file (mutation stores vertex graphs only)'); continue
    g = graphs_all[key]; ins, segA, segB, segC = build(g); MAP = family_map(segA + segB + segC)
    test = rng.integers(-5, 6, (6, NV))
    direct = evaluate_fast(Fp, ins, segA, segB, segC, MAP, test)
    poly = d['graphs'][key]['poly']
    for row, dv in zip(test, direct):
        u1, u2, x11, x12, x21, x22, y1, y2, s, t1, t2 = [int(z) for z in row]
        vars9 = (u1, u2, x11, x12, x21, x22, y1, y2, s*s, s*t1, t1*t1 + t2*t2)
        v = 0
        for m, c in poly:
            t = int(c)
            for xi, ei in zip(vars9, m):
                if ei: t *= xi**ei
            v += t
        good = (v - int(dv)) % P4 == 0; ok &= good
    print(case, key, 'agree at 6 fresh points mod', P4, ':', good)
print('ALL AGREE' if ok else 'MISMATCH')
