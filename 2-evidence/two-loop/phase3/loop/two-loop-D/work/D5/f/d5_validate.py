"""Track D, INSTR-D-0005 (D5.1): validation of the fast [P1P1] evaluator against the direct 352-dim evaluator (d5_core.brute,
a = 1, b = 0) mod p, one random point per graph, all 26 graphs of gauge1 and the 14 vertex graphs of the mutation case.
Relation: fast = 2^(1+nC) brute (the direct evaluator uses Pi unscaled).  Run: python3 -B d5_validate.py"""
import time, numpy as np
exec(open('d5_core.py').read())
P = 1048549
ok_all = True
import sys as _s
CASES = _s.argv[1:] or ['gauge1', 'mutation']
for case in CASES:
    H, ms = case_H2(case); G = Grav(P, H, ms); rng = np.random.default_rng(2024)
    for g in graphs():
        ins = build(g)[0]
        if case == 'mutation' and not (ins['x'] or ins['y']): continue
        pts = rng.integers(-4, 5, (1, 9)); t0 = time.time()
        fv = int(fast_p1p1(G, g, pts)[0]); bv = int(brute(G, g, pts, 1, 0)[0])
        ok = fv == (bv*2**(1 + len(ins['C']))) % P; ok_all &= ok
        print(case, '%s|%s|%s' % g, 'agree' if ok else 'MISMATCH', '(%.0fs)' % (time.time() - t0), flush=True)
print('ALL AGREE' if ok_all else 'MISMATCH FOUND')
