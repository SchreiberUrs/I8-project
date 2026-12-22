#!/usr/bin/env python3
"""Builds and stores the first-order class c5 and the seven-leg tensor c7 of the twisted model.

Strategy agent B, I8 project, stage S0b.   python3 -B build_c5_c7.py c5 | c7

  c5: the unique first-order class of E(5,10) at five legs (night/cohomology_total.py), normalized so
      that its block with one form is det(a, k1..k4) det(x_a . k_b);  blocks with 1, 3, 5 forms.
  c7: the solution of the ten Ward equations on the positive seven-leg spaces with 1, 3, 5, 7 forms
      (night/ward_seven.py with the argument `all`), scaled by the second-order equation in the
      block with one form,  delta_V c7 + B(c5, c5) = 0.
Output: c5.pkl, c7.pkl (term lists; see cochains.Cochain).  About 13 s and about 21 minutes.
"""
import sys, time, pickle
import numpy as np
from cochains import *
import cohomology_total as CT
from ambiguity_a2 import nullspace
from second_order_lead import det4

inv = lambda v: pow(int(v) % P, P - 2, P)

def build_c5():
    rng = np.random.default_rng(606)
    C5 = CT.bases(5, 1, rng); Dm, cols = CT.delta_matrix(C5, 5, 1, rng); N5 = nullspace(Dm); assert N5.shape[1] == 1
    idx = {a: [c for c, (aa, t_) in enumerate(cols) if aa == a] for a in (1, 3, 5)}
    cfg = rand_cfg(rng, 6, 1, 4); kF, aF, kV, xV = cfg
    M = ((xV[:, :, None, :] * kV[:, None, :, :]) % P).sum(axis=3) % P
    target = det5(np.concatenate([aF[:, :1], kV], axis=1)) * det4(M) % P
    blk1, b1 = C5[1]
    actual = blk1.eval(merge(b1, N5[idx[1], 0]), blk1.tables(cfg))
    sc = {int(t_) * inv(a_) % P for t_, a_ in zip(target, actual)}; assert len(sc) == 1, "one-form block is not det * det"
    N5 = N5[:, 0] * sc.pop() % P
    c5 = Cochain(5)
    for a in (1, 3, 5): c5.add(C5[a][0], merge(C5[a][1], N5[idx[a]]))
    pickle.dump(c5.dump(), open("c5.pkl", "wb"))
    print("c5 stored: terms per block %s" % {a: len(c5.blocks[a][1]) for a in c5.blocks})

def build_c7():
    import ward_seven as WS
    sys.argv = [sys.argv[0], "all"]
    blocks, offs, N7, y = WS.main()
    assert N7.shape[1] == 1, "Ward solution not unique"
    D1 = len(blocks[1][1]); lam = {int(y[i]) * inv(N7[i, 0]) % P for i in range(D1) if N7[i, 0]}
    assert len(lam) == 1, "Ward solution and second-order solution are not proportional"
    W = N7[:, 0] * lam.pop() % P
    c7 = Cochain(7)
    for a in sorted(blocks):
        blk, basis = blocks[a]; c7.add(blk, merge(basis, W[offs[a]:offs[a] + len(basis)]))
    pickle.dump(c7.dump(), open("c7.pkl", "wb"))
    pickle.dump({"W": W, "offs": offs, "dims": {a: len(blocks[a][1]) for a in blocks}}, open("c7_coordinates.pkl", "wb"))
    print("c7 stored: dims %s; merged terms per block %s" % ({a: len(blocks[a][1]) for a in blocks}, {a: len(c7.blocks[a][1]) for a in c7.blocks}))

if __name__ == "__main__":
    t0 = time.time()
    (build_c5 if sys.argv[1] == "c5" else build_c7)()
    print("seconds: %.0f" % (time.time() - t0))
