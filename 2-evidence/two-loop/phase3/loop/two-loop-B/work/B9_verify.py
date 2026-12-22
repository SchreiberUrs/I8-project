"""Offline integrity and independent arithmetic checks for REPORT-B-0009."""
import argparse
import ast
import hashlib
import json
import os
import subprocess
import sys
from fractions import Fraction
from pathlib import Path

WORK = Path(__file__).resolve().parent
TRACK = WORK.parent
LOOP = TRACK.parent
PROJECT = LOOP.parent
MATERIALS = PROJECT.parent
MANIFEST = WORK / "B9-manifest.json"
REPLAYS = (
    "B9_modes_recheck.py",
    "B9_radius_filter.py",
    "B9_ordinary_return.py",
    "B9_zero_recoil.py",
    "B9_pole_recheck.py",
    "B9_sextic_soft_recheck.py",
    "B9_sextic_three_joint.py",
    "B9_symmetric_transfer.py",
    "B9_flux_recheck.py",
    "B9_flux_paths.py",
    "B9_contact_minor_recheck.py",
)


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def receipt(name):
    return json.loads((WORK / ("B9-" + name + ".json")).read_bytes())


def selected():
    files = {p for p in WORK.glob("B9*") if p.is_file() and p != MANIFEST}
    files.update((TRACK / "outbox").glob("NOTE-B-0009-*.md"))
    files.update((
        TRACK / "inbox" / "INSTR-B-0009.md", LOOP / "PROTOCOL.md",
        TRACK / "outbox" / "REPORT-B-0008.md", WORK / "B8-manifest.json",
        LOOP / "two-loop-A/outbox/REPORT-A-0012.md",
        LOOP / "two-loop-A/outbox/NOTE-A-0013-1.md",
        LOOP / "two-loop-A/outbox/NOTE-A-0013-2.md",
        LOOP / "two-loop-A/work/A0012-final-manifest.json",
        PROJECT / "work/two-loop-strategy/TWO-LOOP-STRATEGY.md",
        PROJECT / "work/two-loop-strategy/TWO-LOOP-PROOFS.md",
        PROJECT / "work/audit-two-loop-strategy/AUDIT-two-loop-strategy.md",
        PROJECT / "work/audit-two-loop-strategy/audit-receipt.json",
        PROJECT / "work/six-particle-check/SIX-PARTICLE-CHECK.md",
        PROJECT / "work/six-particle-check/FOLLOWUP-NORMALIZATION.md",
        PROJECT / "work/six-particle-check/exact-results.json",
        PROJECT / "work/six-particle-check/source-hashes.json",
        MATERIALS / "I8/2-evidence/provenance/collab/certificates/order3-diagnostics/ordinary-transfer/D9-ordinary-ten-wave.zip",
        MATERIALS / "I8/2-evidence/provenance/collab/certificates/nine-leg-reference/nine-leg-reference-audit.zip",
        MATERIALS / "I8/2-evidence/provenance/collab/certificates/order3-diagnostics/D2-audit.zip",
        MATERIALS / "I8/2-evidence/two-loop/gateA/A2-clifford-lab.py",
        PROJECT / "work/two-loop-strategy/verify_six_wave_lift.py",
        MATERIALS / "I8/2-evidence/provenance/collab/certificates/order3-centered-separation/order3-centered-separation.zip",
    ))
    # Include direct/transitive track-local Python imports, including earlier instructions' certificates reused here.
    pending = [p for p in files if p.parent == WORK and p.suffix == ".py"]
    while pending:
        p = pending.pop()
        tree = ast.parse(p.read_text(encoding="utf-8-sig"))
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                modules = [item.name for item in node.names]
            elif isinstance(node, ast.ImportFrom) and node.module:
                modules = [node.module]
            else:
                continue
            for module in modules:
                imported = WORK / (module.split(".")[0] + ".py")
                if imported.is_file() and imported not in files:
                    pending.append(imported)
                    files.add(imported)
    return files


def check_controls():
    for name in ("STOP", "PAUSE"):
        if any((parent / name).is_file() for parent in (LOOP, TRACK)):
            raise SystemExit(name)


def arithmetic():
    q = Fraction
    d = receipt("contact-span")
    assert (d["rank"], d["determinant"], d["p"]) == (262, 13632, 65537)
    checks = receipt("contact-minor-recheck")["results"]
    assert (checks["1009"]["determinant"], checks["65537"]["determinant"]) == (585,13632)
    assert receipt("weighted-fixed")["all_262_equal"]
    d = receipt("ten-universal-recheck")
    assert (d["rank"], d["det_mod1009"], d["exact_physical"]) == (3653, 754, 400)
    d = receipt("volume-height-recheck")
    assert (d["minor_mod1009"], d["independently_rebuilt_entries"], d["ordered_clifford"]["components"]) == (807, 13456, 2352)
    d = receipt("ordinary-return")["parameters"]
    assert (d["bilinears"], q(d["det"])) == (12, 128)
    d = receipt("compact-modes-recheck")
    assert (d["minor_values"], d["exceptional_kernels"]) == (144, 40)
    d = receipt("radius-filter")
    for key in ("universal", "with_NS_reflection"):
        item = d[key]
        rw = list(zip(map(q, item["radii"]), map(q, item["weights"])))
        assert len(rw) == len(item["powers"])
        assert all(sum(w * r**k for r, w in rw) == int(k == 0) for k in item["powers"])
    assert q(d["secondary_over_primary_per_zeta3"]) == q(2,189)
    d = receipt("zero-recoil")["upper"]
    assert (d["rank"], d["gram_rank"], d["proper_charged_subsets"]) == (5,2,508)
    d = receipt("pole-recheck")
    assert (d["gram_leading_order"], d["mixed_minor_mod1009"]) == (3,461)
    x,y,z = map(q,d["euclidean_minimum"])
    assert y == -x/2 and z == x/2
    assert receipt("sextic-soft-recheck")["combined_minor_mod1009"] == 216
    d = receipt("sextic-three-joint")
    assert d["joint_dimension"] == 3 and d["projections"]["4,2"]["nonambient_angular_rank"] == 3
    assert receipt("symmetric-transfer")["independent_checks"] == 92
    assert {k:v["rank"] for k,v in receipt("flux-recheck")["blocks"].items()} == {"0,10,0":57,"1,9,0":84}
    assert all(len(path)==11 for path in receipt("flux-paths")["paths"].values())
    print("Independent receipts and all radius moments agree.", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seal", action="store_true", help="create the initial manifest once")
    parser.add_argument("--replay", action="store_true", help="rerun eleven arithmetic generators sequentially")
    options = parser.parse_args()
    check_controls()
    if options.seal:
        paths = {Path(os.path.relpath(p, WORK)).as_posix():digest(p) for p in selected()}
        with MANIFEST.open("x", encoding="utf-8", newline="\n") as stream:
            stream.write(json.dumps(paths, indent=2, sort_keys=True) + "\n")
    files = json.loads(MANIFEST.read_bytes())
    def verify():
        for relative, expected in files.items():
            if digest(WORK / relative) != expected:
                raise ValueError("Hash mismatch on " + relative)
    verify()
    arithmetic()
    if options.replay:
        for name in REPLAYS:
            check_controls()
            subprocess.run([sys.executable, "-B", name], cwd=WORK, check=True)
        verify()
        arithmetic()
    print(len(files), "pinned files; manifest SHA256", digest(MANIFEST), flush=True)


if __name__ == "__main__":
    main()
