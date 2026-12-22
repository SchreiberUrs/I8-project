#!/usr/bin/env python3
"""Dimensions of the positive cochain spaces at seven legs, against the release.

Strategy agent B, I8 project, night task (FOLLOWUP-005, item 2).   python3 -B positive_dims.py <forms> [legs]

The order-three paper (component.tex) counts, at seven points, the conserved, graded-invariant
positive jets by form count 1, 3, 5, 7:  67, 585, 497, 31.  "Positive" there: a vector leg enters
through its Taylor coefficients of order at least two, a form leg through those of its potential
of order at least two (the two-form k ^ a with at least one more momentum).
Here: the span, as functions on the locus of total momentum zero, of the SL(5)-invariant monomials
of ambiguity_blocks.py in which the momentum of every leg occurs at least twice (for a form leg,
counting the one inside k ^ a).  Same degrees as before: d = 7(N-3)/2 + 1/2 + a/2.
If the twisted cochain complex is the reduced model of the release, the dimensions must agree.
Control: the unconstrained space (for one form: 770).
"""
import sys, time
import numpy as np
import ambiguity_blocks as AB
from ambiguity_blocks import Block, rank, P

class PositiveBlock(Block):
    def random_mono(self, rng):
        nF, nV, n, nd = self.nF, self.nV, self.n, self.nd
        nslots = nV + 5 * nd; nfree = nslots - 2 * nF
        need = [i for i in range(nF)] + [nF + m for m in range(nV) for _ in range(2)]
        if len(need) > nfree: raise ValueError("no positive monomials in this degree")
        while True:
            free = need + [int(t) for t in rng.integers(0, n, size=nfree - len(need))]
            toks = [int(t) for t in rng.permutation(np.array(free + list(range(self.ncov, self.ncov + 2 * nF))))]
            xt = toks[:nV]
            if any(xt[m] == nF + m for m in range(nV)): continue
            ds = [toks[nV + 5 * r: nV + 5 * r + 5] for r in range(nd)]
            if any(len({self.base(t) for t in dd}) < 5 for dd in ds): continue
            return (xt, ds)

if __name__ == "__main__":
    a = int(sys.argv[1]); N = int(sys.argv[2]) if len(sys.argv) > 2 else 7
    d = (7 * (N - 3) + 1 + a) // 2
    t0 = time.time(); rng = np.random.default_rng(1000 + 10 * N + a)
    blk = PositiveBlock(a, N - a, d)
    basis, hist = blk.span(rng, int(sys.argv[3]) if len(sys.argv) > 3 else 900, batch=int(sys.argv[4]) if len(sys.argv) > 4 else 150, patience=4)
    print("%d legs, %d forms, %d momenta: positive cochains, dim %d; sampling history %s   (%.0f s)" % (N, a, d, len(basis), hist[-5:], time.time() - t0))
