"""Track D, INSTR-D-0007: are the [P2P2] numerators of A|C and B|C (and of C|A and C|B) the same polynomial, as the stored [P1P2]
gauge1 polynomials are?  Both graphs are evaluated with the fused evaluator at the same fresh Gram points (the numerator is a
polynomial in the Gram variables, so equal polynomials give equal values; unequal ones differ at random points with probability
about 1 - deg/p per point).  Run: python3 -B d7_equiv.py"""
import numpy as np
import d7_p2p2 as D
from d6_gram import realize
NS = D.NS
H, ms = NS['case_H2']('gauge1'); G = NS['Grav'](1048573, H, ms); rng = np.random.default_rng(71)
rows = rng.integers(0, G.p - 2, (4, 9)); pts = realize(rows, G.p)
for a, b in [(('A', 'C', None), ('B', 'C', None)), (('C', 'A', None), ('C', 'B', None))]:
    va = D.fast_p2p2_fused(G, a, pts); vb = D.fast_p2p2_fused(G, b, pts)
    print(a, b, '[P2P2] equal at 4 random Gram points mod p:', bool(np.array_equal(va, vb)), flush=True)
