"""Offline manifest, exact consistency checks and optional independent replays for B10."""
import argparse
import ast
import hashlib
import json
import os
import subprocess
import sys
from fractions import Fraction as Q
from pathlib import Path

WORK = Path(__file__).resolve().parent
TRACK = WORK.parent
LOOP = TRACK.parent
PROJECT = LOOP.parent
A = LOOP / "two-loop-A"
STRATEGY = PROJECT / "work/two-loop-strategy"
EVIDENCE = PROJECT.parent / "I8/2-evidence"
CERTS = EVIDENCE / "provenance/collab/certificates"
GATE = EVIDENCE / "two-loop/gateA"
GRAM = Path(__file__).resolve().parents[3]/"vendor/Codex/I8-allorder/night-rank4"
MANIFEST = WORK / "B10-manifest.json"
DIRECTORIES = (
    WORK, A / "work", TRACK / "outbox", A / "outbox", STRATEGY, GATE, GRAM,
    CERTS / "order3-centered-separation", CERTS / "order3-diagnostics",
    CERTS / "order3-diagnostics/ordinary-transfer",
)
REPLAYS = (
    "normal_recheck", "angular_residue", "metric_cartesian", "ghost_projective",
    "nested_ghost", "simplex_sphere", "price_recheck", "lower_criterion",
    "moving_recheck", "library_recheck", "flag_recheck", "upper_branches", "upper_price",
)
# The historical host-rate receipt is intentionally fixed. All other mathematical
# generators can be rerun from their input receipts, one process at a time.
GROUPS = (
    "normal_trace normal_recheck adapted_contact contact_exact metric_samples metric_cartesian angular_residue heat_boxes",
    "ghost_heat ghost_sew ghost_worldline ghost_projective quartic_ward quintic_ward",
    "neutral_transport neutral_inverse neutral_fixture upper_spin upper_spin_exact",
    "nested_quadrature nested_ghost rank_five_contact rank_five_exact",
    "canonical_fp canonical_physical canonical_inverse canonical_jets ray_parametrix ray_recheck",
    "neutral_killing killing_recheck killing_contact killing_contact_recheck killing_haar",
    "simplex_sphere heat_price price_recheck protected_tensor protected_span protected_span_recheck",
    "correlated_inverse moving_frame fifth_probe moving_recheck lower_criterion neutral_library library_recheck",
    "flag_packet flag_packet@164 flag_packet@91 flag_recheck upper_branches upper_price",
)

def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()

def receipt(stem):
    return json.loads((WORK / ("B10-" + stem + ".json")).read_bytes())

def controls():
    for name in ("STOP", "PAUSE"):
        if (LOOP / name).is_file() or (TRACK / name).is_file():
            raise SystemExit(name)

def resolve_input(name, expected):
    candidates = [directory / name for directory in DIRECTORIES]
    for path in candidates:
        if path.is_file() and digest(path) == expected:
            return path
    raise ValueError("No input with its recorded hash: " + name)

def selected():
    files = {p for p in WORK.glob("B10*") if p.is_file() and p != MANIFEST}
    notes = set((TRACK / "outbox").glob("NOTE-B-0010-*.md"))
    assert len(notes) == 20
    files.update(notes)
    files.update((
        TRACK / "inbox/INSTR-B-0010.md", LOOP / "PROTOCOL.md", TRACK / "outbox/REPORT-B-0009.md",
        TRACK / "outbox/NOTE-B-0009-34.md", WORK / "B9-manifest.json",
        A / "outbox/REPORT-A-0012.md", A / "work/A0012-final-manifest.json",
        A / "outbox/REPORT-A-0013.md", A / "work/A0013-final-manifest.json",
        A / "outbox/REPORT-A-0015.md", A / "work/A0015-manifest.json",
        STRATEGY / "TWO-LOOP-STRATEGY.md", STRATEGY / "TWO-LOOP-PROOFS.md",
    ))
    deps = {}
    for rec in WORK.glob("B10-*.json"):
        if rec == MANIFEST:
            continue
        for name, value in json.loads(rec.read_bytes()).get("inputs", {}).items():
            deps.setdefault(name, set()).add(value)
    for name, values in deps.items():
        for value in values:
            files.add(resolve_input(name, value))
    # Resolve project-local Python imports of any pinned source, including track A.
    stack = [p for p in files if p.suffix == ".py"]
    while stack:
        path = stack.pop()
        tree = ast.parse(path.read_text(encoding="utf-8-sig"))
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                names = [a.name for a in node.names]
            elif isinstance(node, ast.ImportFrom) and node.module:
                names = [node.module]
            else:
                continue
            for name in names:
                basename = name.split(".")[0] + ".py"
                for directory in dict.fromkeys((path.parent, WORK, A / "work", STRATEGY, GATE)):
                    imported = directory / basename
                    if imported.is_file():
                        if imported not in files:
                            files.add(imported)
                            stack.append(imported)
                        break
    return files

def arithmetic():
    d = receipt("normal-recheck")
    assert d["cartesian_coefficients"] == 420
    assert Q(d["benchmark"]["coefficient_over_pi"]) == Q(1,47912699577600)
    assert len(receipt("normal-trace")["coefficients"]["12"]) == 49
    a, b = map(Q, receipt("heat-boxes")["normalized_coefficients"])
    assert (a, b) == (Q(438,48*5791500), Q(-53,48*5791500))
    assert receipt("angular-residue")["independent_tensor_coefficients"] == 22784
    assert receipt("metric-cartesian")["tests"] == 617
    assert receipt("ghost-sew")["literal_three_form_tests"] == 363
    d, e = receipt("ghost-worldline"), receipt("ghost-projective")
    assert list(map(Q,d["one_external_order"])) == list(map(Q,e["one_external_order"]))
    signed = -Q(e["four_flux_vertex_units"])/2
    assert signed == Q(d["commuting_trace_log_weight_minus_half"]) == Q(-31,2425580416116000)
    assert Q(receipt("nested-ghost")["signed_four_vertex_units"]) == Q(2,3)*signed
    assert receipt("nested-quadrature")["exact_nested_convolutions"] == 2520
    assert receipt("quartic-ward")["full_positive_spin_coefficients"] == [0,0]
    assert Q(receipt("quintic-ward")["closed_density_to_mass_determinant"]) == Q(243,4)
    d = receipt("rank-five-exact")
    assert (d["exactly_nonzero_products"],d["total_products"],d["integer_determinants"]) == (1386,1848,1890504)
    assert Q(d["raw_upper"]).denominator == 14641
    assert receipt("killing-recheck")["nonzero_physical_spin_waves"] == 4407
    assert receipt("killing-haar")["residues"]["1009"] == [12,527,874]
    assert [v["geometric_span"] for v in receipt("protected-span")["dimensions"].values()] == [159,153]
    assert receipt("simplex-sphere")["nonzero_periods"] == 18
    assert sum(receipt("price-recheck")["rational_orientation_checks"].values()) == 7832
    assert receipt("heat-price")["minimum_original_dense_rank"] == 11006088128519218140
    assert receipt("lower-criterion")["reconstructed_with_two_calibrations"] == ["-2/3","-2/3"]
    assert receipt("canonical-fp")["stored_integer_entries"] == 2096
    layers = receipt("moving-frame")["results"]
    assert layers["RS"]["layers"] == [352,244,157,71,12,0]
    assert layers["boson"]["layers"] == [231,170,93,41,8,0,0]
    library = receipt("neutral-library")
    assert digest(WORK/library["packet"]) == library["packet_sha256"]
    assert receipt("library-recheck")["full_fibre_matrix_comparisons"] == [144,144,144,252]
    for row in (0,164,91):
        for spec in receipt("flag-packet-"+str(row))["results"].values():
            assert digest(WORK/spec["file"]) == spec["sha256"]
    assert sum(v["finite_open_nonzero_entries"] for v in receipt("flag-recheck")["results"].values()) == 207101
    d = receipt("upper-branches")
    assert d["all_1848_archived_maximum_neutral_degree"] == {"H":4,"C":4,"S":1}
    assert sum(v["complete_charged_subset_values"] for row in d["results"].values() for v in row.values()) == 12192
    d = receipt("upper-price")
    assert (d["distinct_neutral_segment_keys_one_ray"],d["total_bare_neutral_label_allocations"]) == (71808,476800380)
    assert sorted(v["ordinary_sews"] for v in d["exact_sign_filter"].values()) == [1280,1792,2304]

def verify(files):
    for relative, expected in files.items():
        if digest(WORK / relative) != expected:
            raise ValueError("Changed manifest file: " + relative)
    arithmetic()

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--seal", action="store_true", help="write the initial manifest once")
    modes.add_argument("--replay", action="store_true", help="rerun selected independent checks")
    modes.add_argument("--full", action="store_true", help="rerun all deterministic B10 generators")
    args = parser.parse_args()
    controls()
    if args.seal:
        arithmetic()
        vals = {Path(os.path.relpath(p,WORK)).as_posix():digest(p) for p in selected()}
        with MANIFEST.open("x",encoding="utf-8",newline="\n") as f:
            f.write(json.dumps(vals,sort_keys=True,indent=2)+"\n")
    files = json.loads(MANIFEST.read_bytes())
    verify(files)
    if args.full or args.replay:
        items = [n for group in GROUPS for n in group.split()] if args.full else REPLAYS
        for word in items:
            controls()
            name, _, row = word.partition("@")
            cmd = [sys.executable,"-B","B10_"+name+".py"]
            if row:
                cmd.extend(["--row",row])
            print("Replaying",word,flush=True)
            subprocess.run(cmd,cwd=WORK,check=True)
        verify(files)
    print(len(files),"files verified, manifest SHA256",digest(MANIFEST),flush=True)

if __name__ == "__main__":
    main()

