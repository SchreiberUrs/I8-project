"""Track D, INSTR-D-0005 (D5.1): validation of the fast [P1P2] evaluator against the direct 352-dim evaluator, mod p, one random
point per listed graph:  fast_p1p2 == -(brute(P1_x, P2_y) + brute(P2_x, P1_y)) * 2^(1+nC)   (sign: P = a P1 - b P2).
Run: python3 -B d5_validate_p1p2.py "A|B|None" "C|C|(1, 2)" ..."""
import sys, time, numpy as np
exec(open('d5_core.py').read())
H, ms = case_H2('gauge1'); G = Grav(1048573, H, ms); p = G.p
rng = np.random.default_rng(11)
gl = sys.argv[1:] 
for gs in gl:
    s1, s2, o = gs.split('|'); g = (s1, s2, None if o == 'None' else tuple(int(x) for x in o.strip('()').split(',')))
    pts = rng.integers(-3, 4, (1, 9)); ins = build(g)[0]
    t0 = time.time(); fv = int(fast_p1p2(G, g, pts)[0]); t1 = time.time()
    bv = (-int(brute(G, g, pts, 1, 0, 0, 1)[0]) - int(brute(G, g, pts, 0, 1, 1, 0)[0])) % p
    print(gs, 'fast == 2^(1+nC) brute:', fv == (bv*2**(1 + len(ins['C']))) % p, '(%.1fs fast)' % (t1 - t0), flush=True)
