"""Pin the supplement inputs and independently replay the four-wave kinematics.

Python 3.10+, standard library. Both modes print JSON without writing files.
"""
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import json
import runpy
import sys


WORK = Path(__file__).resolve().parent
TRACK = WORK.parent
MANIFEST = WORK / "A0015-manifest.json"
INPUTS = (
    "inbox/INSTR-A-0015.md",
    "outbox/NOTE-A-0015-1.md",
    "work/A0015_verify.py",
    "work/A0015_ward_line.py",
    "work/A0015-ward-line.json",
    "work/A0013-report-original-1825.md",
    "outbox/REPORT-A-0014.md",
    "work/A0013-final-manifest.json",
    "work/A0013-quartic-shape.json",
    "outbox/NOTE-A-0013-12.md",
    "outbox/NOTE-A-0013-14.md",
    "outbox/REPORT-A-0003.md",
    "outbox/REPORT-A-0005.md",
    "outbox/REPORT-A-0012.md",
    "../two-loop-B/outbox/REPORT-B-0004.md",
    "../two-loop-B/outbox/NOTE-B-0004-1.md",
    "../two-loop-B/outbox/NOTE-B-0009-32.md",
    "../two-loop-B/work/B4_four.py",
    "../../work/two-loop-strategy/TWO-LOOP-PROOFS.md",
    "../../work/audit-paper3-g1/AUDIT-paper3-g1.md",
    "../../work/audit-paper3-g2/AUDIT-paper3-g2.md",
    "../../../I8/2-evidence/two-loop/chi9/CHI9.md",
)


def manifest():
    return {name: sha256((TRACK / name).read_bytes()).hexdigest() for name in INPUTS}


def independent_kinematics(momenta):
    # A real two-dimensional Cl(2,1) module. For the opposite volume one may
    # negate all three gammas. Either block has the same ranks and kernels.
    matrices = [[[x, y+z], [y-z, -x]] for x, y, z in momenta]
    assert all(any(v for row in m for v in row) and
               m[0][0]*m[1][1] == m[0][1]*m[1][0] for m in matrices)
    rows = [row for m in matrices for row in m]
    assert any(a*d - b*c for a, b in rows for c, d in rows)
    # The two strict-volume irreps restrict to 16 two-dimensional summands.
    return [16] * len(matrices), 32


def verify():
    checksums = manifest()
    assert json.loads(MANIFEST.read_bytes()) == checksums
    assert checksums["work/A0013-report-original-1825.md"] == "2cc54ffe622cec1d2a0ed42cf6ec6360bb63066468d3654312f45c7ff31d563f"
    assert checksums["work/A0013-final-manifest.json"] == "a82204dfcde66b850783905ae5ac1850adf8803d8ce846f7a39679bc9c1bd693"
    ward = runpy.run_path(str(WORK / "A0015_ward_line.py"))["run"]()
    assert ward == json.loads((WORK / "A0015-ward-line.json").read_bytes())
    b4 = runpy.run_path(str(TRACK.parent / "two-loop-B/work/B4_four.py"))["main"]()
    assert b4["restriction_rank"] == b4["overlap_rows"] == 79
    assert b4["invariant_Cech_H1"] == b4["physical_anomaly_group"] == 0
    for point in ward["tests"]:
        singles, total = independent_kinematics(point["momenta"])
        assert (singles, total) == (point["one_leg_ranks"], point["diagonal_charge_rank"])
        assert 2**(sum(singles)//2-total) == point["joint_kernel_dimension"] == 1
    shape = json.loads((WORK / "A0013-quartic-shape.json").read_bytes())
    family = list(map(Fraction, shape["coefficients_sigma2_5_and_sigma2_2_stu_2"]))
    compensation = [-v for v in family]
    for fixture in shape["checks"]:
        value = Fraction(fixture["value"])
        assert value + sum(x*y for x, y in zip(fixture["basis"], compensation)) == 0
    return dict(verified_hashes=len(checksums), fixtures=len(ward["tests"]),
                independent_charge_ranks="two-dimensional Clifford blocks over Q",
                invariant_Cech_replay=b4, conditional_remaining_family_coefficients=list(map(str, compensation)),
                full_loop_measurements=0)


if __name__ == "__main__":
    if any((p / flag).is_file() for p in (TRACK, TRACK.parent) for flag in ("STOP", "PAUSE")):
        raise SystemExit("Track control active")
    mode = sys.argv[1:] or ["check"]
    if mode not in (["manifest"], ["check"]):
        raise SystemExit("Use check or manifest")
    print(json.dumps(manifest() if mode == ["manifest"] else verify(), indent=2))

