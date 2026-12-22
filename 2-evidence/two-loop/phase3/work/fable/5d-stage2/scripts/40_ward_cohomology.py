"""
40_ward_cohomology.py -- S4 / cheap number 1: the ghost-number-one cohomology of the rigid supersymmetry differential
on polynomial four-point tensors of the five-dimensional minimal supergravity multiplet.

Complex (five-dimensional analogue of the group of Proposition 6.1 of paper 3):
    C^g(D) = totally antisymmetric, Sp(4) x SL(2)^n invariant polynomials in (lambda_i, z_i, eta_i), cubic in each z_i,
             of degree g in the constant commuting ghosts (eps_1, eps_2) and of spinor degree D in lambda,
    Q : C^g(D) -> C^{g+1}(D+1),     Q = sum_i <eps_1 theta_i> + <eps_2 lambda_i^a> eps_ab d/d eta_ib .
H^0(D0) = supersymmetric local contacts of momentum degree D0/2;  H^1 = Ward-closed ghost-one tensors modulo variations of
contacts: the candidate space for a supersymmetry anomaly or obstruction read with one supersymmetry ghost.

Usage:   python3 40_ward_cohomology.py D0 [r] [seed]        (D0 = 2 x momentum degree; r = R-charge sector, default 0)
         python3 40_ward_cohomology.py table                (D0 = 8, ..., 16 in the R-charge sectors 0 and 2; about 3 min)
Exactness: ranks over the prime field F_P, P = 2147483629, at random rational kinematics reduced mod P; the number of
points is doubled until every rank is stable.  Ranks over F_P are lower bounds for ranks over Q; equality is generic.
"""
import json
import os
import sys
from ward4 import *

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "outputs")


def run(D0, r=0, seed=5):
    rng = random.Random(seed)
    print("n = 4, D0 = %d (momentum degree %s, relative weight %s), R-charge sector %d, seed %d" % (D0, Fr(D0, 2), Fr(D0, 2) - 2, r, seed), flush=True)
    res = ward_complex(4, D0, r, rng)
    ok = res["QQ_zero"] and res["rank_E1"] == res["d1"] and res["rank_E1_with_QE0"] == res["rank_E1"] and res["H1"] >= 0 and res["H0"] >= 0
    print("  dim C^0 = %d, dim C^1 = %d;  rank Q|C^0 = %d, rank Q|C^1 = %d" % (res["d0"], res["d1"], res["r0"], res["r1"]))
    print("  Q^2 = 0 on the bases: %s;  Q(C^0) inside the enumerated C^1: %s" % (res["QQ_zero"], res["rank_E1_with_QE0"] == res["rank_E1"]))
    print("  H^0 = %d   (supersymmetric four-point contacts of this degree)" % res["H0"])
    print("  H^1 = %d   (candidate space with one supersymmetry ghost and four fields)" % res["H1"])
    print("  %s   [%.0f s]" % ("CHECKS PASSED" if ok else "CHECK FAILED", res["time"]), flush=True)
    res["D0"] = D0; res["r"] = r; res["seed"] = seed; res["ok"] = ok
    with open(os.path.join(OUT, "ward_n4_D%d_r%d_seed%d.json" % (D0, r, seed)), "w") as fh:
        json.dump(res, fh)
    return res


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    if len(sys.argv) > 1 and sys.argv[1] == "table":
        allok = True
        rows = []
        for r in (0, 2):
            for D0 in (8, 10, 12, 14, 16):
                res = run(D0, r)
                allok &= res["ok"]
                rows.append(res)
        print()
        print("summary (four fields):")
        print("  R-charge  momentum degree  weight  dim C^0  dim C^1  rank Q|C^0  rank Q|C^1  H^0  H^1")
        for res in rows:
            print("  %8d  %15d  %6d  %7d  %7d  %10d  %10d  %3d  %3d" % (res["r"], res["D0"] // 2, res["D0"] // 2 - 2, res["d0"], res["d1"], res["r0"], res["r1"], res["H0"], res["H1"]))
        print("ALL CHECKS PASSED" if allok else "SOME CHECK FAILED")
    else:
        D0 = int(sys.argv[1]); r = int(sys.argv[2]) if len(sys.argv) > 2 else 0; seed = int(sys.argv[3]) if len(sys.argv) > 3 else 5
        res = run(D0, r, seed)
        print("ALL CHECKS PASSED" if res["ok"] else "SOME CHECK FAILED")
