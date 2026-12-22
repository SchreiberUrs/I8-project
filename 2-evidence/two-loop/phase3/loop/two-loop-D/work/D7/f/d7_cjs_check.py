"""Track D, INSTR-D-0007: pointwise check of the decomposition and normalisation used for the CJS combination.
For P = a P1 - b P2 at both vertices, brute(a, b) (d5_core, direct 352-dim) must satisfy, with the fast-evaluator scale 2^(1+nC),
   2^(1+nC) brute(1, 1) = [P1P1] - [P1P2] + [P2P2]   (fast_p1p1_tau, fast_p1p2_tau, fast_p2p2_fused),
so the assembled 144 (S11 - S12 + S22) is the CJS (a = b = 12) two-point function in the units of the stored numerators.
Run: python3 -B d7_cjs_check.py"""
import numpy as np
import d7_p2p2 as D, d6_fast as F
NS = D.NS
H, ms = NS['case_H2']('gauge1'); G = NS['Grav'](1048573, H, ms); p = G.p; rng = np.random.default_rng(41); ok = True
for g in [('A', 'B', None), ('x', 'y', None), ('C', 'x', None), ('A', 'C', None)]:
    ins = NS['build'](g)[0]; nC = len(ins['C']); pts = rng.integers(-4, 5, (1, 9))
    s11 = int(F.fast_p1p1_tau(G, g, pts)[0]); s12 = int(F.fast_p1p2_tau(G, g, pts)[0]); s22 = int(D.fast_p2p2_fused(G, g, pts)[0])
    br = int(NS['brute'](G, g, pts, a=1, b=1)[0])
    same = (2**(1 + nC)*br - (s11 - s12 + s22)) % p == 0; ok &= same
    print(g, '2^(1+nC) brute(1,1) == [P1P1] - [P1P2] + [P2P2] mod p:', same, flush=True)
print('ALL AGREE' if ok else 'MISMATCH')
