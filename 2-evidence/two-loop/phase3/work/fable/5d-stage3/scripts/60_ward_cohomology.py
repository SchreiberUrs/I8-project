"""
60_ward_cohomology.py -- Ward cohomology of rigid supersymmetry on totally antisymmetric n-point polynomial tensors.

    python3 60_ward_cohomology.py n D0 [r] [seed] [initial number of blocks]

n = number of legs (4 or 5), D0 = spinor degree at ghost number zero (twice the momentum degree), r = R-charge sector.
H^0 = supersymmetric local contacts; H^1 = Ward-closed tensors with one supersymmetry ghost modulo variations of
contacts.  Relative weight = D0/2 - 2.

Checks in every run: homogeneity of every monomial list under rescaling of the spinors; Q^2 = 0; Q(C^0) inside the
enumerated C^1; the bases stay independent on the common points; all ranks unchanged under doubling the points.
"""
import json
import sys
from wardn import *

if __name__ == "__main__":
    n, D0 = int(sys.argv[1]), int(sys.argv[2])
    r = int(sys.argv[3]) if len(sys.argv) > 3 else 0
    seed = int(sys.argv[4]) if len(sys.argv) > 4 else 5
    print("n = %d, spinor degree D0 = %d (momentum degree %d, relative weight %d), R-charge %d, seed %d, FLINT %s"
          % (n, D0, D0 // 2, D0 // 2 - 2, r, seed, HAVE_FLINT))
    nc0 = int(sys.argv[5]) if len(sys.argv) > 5 else 2500
    res = ward_complex(n, D0, r, seed, nc0=nc0)
    print("  dim C^0 = %d, dim C^1 = %d" % (res["d0"], res["d1"]))
    print("  Q^2 = 0 on the bases: %s;  bases independent on the common points: %s;  Q(C^0) inside C^1: %s;  stable: %s"
          % (res["QQ_zero"], res["rank_E1"] == res["d1"] and res["rank_E0"] == res["d0"],
             res["rank_E1_with_QE0"] == res["rank_E1"], res["stable"]))
    print("  rank Q|C^0 = %d, rank Q|C^1 = %d" % (res["r0"], res["r1"]))
    print("  H^0 = %d, H^1 = %d   (%d points, %.0f s)" % (res["H0"], res["H1"], res["points"], res["time"]))
    with open("../outputs/ward_n%d_D%d_r%d_seed%d.json" % (n, D0, r, seed), "w") as f:
        json.dump({k: v for k, v in res.items()}, f, indent=1, default=str)
    print("ALL CHECKS PASSED" if res["ok"] else "SOME CHECK FAILED")
