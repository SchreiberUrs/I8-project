"""Track D, INSTR-D-0006: bare-line graphs (C|C, no RS insertion on the gravitino lines). Observed exactly on the stored
polynomials: [P1P2] = 2 [P1P1] for C|C(1,2) and C|C(2,1).  This script evaluates [P1P1], [P1P2] and the reference [P2P2]
(d6_p2p2.py, validated against brute) at fresh points mod p and prints the ratios (rational reconstruction mod p).
Run: python3 -B d6_p2p2_cc.py"""
import numpy as np
import d6_fast as F, d6_p2p2 as Q
NS = F.__dict__
def ratrec(a, p):
    r0, r1, s0, s1 = p, a % p, 0, 1
    while r1*r1*2 > p: q = r0//r1; r0, r1, s0, s1 = r1, r0 - q*r1, s1, s0 - q*s1
    return (r1, s1) if s1 > 0 else (-r1, -s1)
H, ms = NS['case_H2']('gauge1'); G = NS['Grav'](1048573, H, ms); p = G.p; rng = np.random.default_rng(31)
for key, g in [('C|C|(1, 2)', ('C', 'C', (1, 2))), ('C|C|(2, 1)', ('C', 'C', (2, 1)))]:
    pts = rng.integers(-4, 5, (1, 9))
    a = int(F.fast_p1p1_tau(G, g, pts)[0]); b = int(F.fast_p1p2_tau(G, g, pts)[0]); c = int(Q.fast_p2p2_tau(G, g, pts)[0])
    inv = pow(a, -1, p)
    print(key, '[P1P2]/[P1P1] =', ratrec(b*inv % p, p), ' [P2P2]/[P1P1] =', ratrec(c*inv % p, p), flush=True)
