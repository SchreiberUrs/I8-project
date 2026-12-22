"""Freeze inputs and replay the A16 algebra, locator metadata and rank bounds.

Run with Python -B. "manifest" emits digests. "check" verifies content and fast
identities. "replay" also regenerates every offline calculation and directly
eliminates the uncompressed homogeneous relation matrix. No files are written.
"""
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from subprocess import run
import json
import os
import sys

WORK = Path(__file__).resolve().parent
TRACK = WORK.parent
LOCAL = (
    "inbox/INSTR-A-0016.md", "../PROTOCOL.md",
    "outbox/REPORT-A-0001.md", "outbox/REPORT-A-0003.md", "outbox/REPORT-A-0005.md",
    "outbox/REPORT-A-0012.md", "outbox/REPORT-A-0013.md", "outbox/REPORT-A-0015.md",
    "../two-loop-B/outbox/REPORT-B-0003.md", "../two-loop-B/outbox/REPORT-B-0004.md",
    "../two-loop-B/outbox/REPORT-B-0009.md",
    "../../work/audit-paper3-g1/AUDIT-paper3-g1.md",
    "../../work/audit-paper3-g2/AUDIT-paper3-g2.md",
    "../../work/two-loop-strategy/TWO-LOOP-PROOFS.md",
    "../../../I8/2-evidence/two-loop/chi9/CHI9.md",
    "work/A0003-pentagon.json", "work/A0003-angular.json",
)
TESTS = dict(geometry="geometry", residues="residues", angular_face="angular-face",
             cartan="cartan", cubic_face="cubic-face",
             finite_model="finite-model", finite_koszul="finite-koszul")
NOTES = tuple(f"outbox/NOTE-A-0016-{i}.md" for i in range(1,7))


def data(name):
    return json.loads((WORK/name).read_bytes())


def digest_map():
    files = list(LOCAL+NOTES)
    files += ["work/A0016_sources.py", "work/A0016_verify.py",
              "work/A0016-primary-sources.json", "work/A0016-source-recheck.json"]
    for script,receipt in TESTS.items():
        files.extend((f"work/A0016_{script}.py",f"work/A0016-{receipt}.json"))
    return {n:sha256((TRACK/n).read_bytes()).hexdigest() for n in files}


def volume():
    from A0016_geometry import gamma, unit
    signs = []
    for i in range(32):
        state = gamma(10,unit(i))
        for j in reversed(range(5)):
            a,b=gamma(j,state),gamma(j+5,state)
            step=[x-y for x,y in zip(a,b)]
            a,b=gamma(j,step),gamma(j+5,step)
            state=[x+y for x,y in zip(a,b)]
        assert all(x==0 for k,x in enumerate(state) if k!=i)
        signs.append(state[i])
    assert signs==[signs[0]]*32 and abs(signs[0])==1
    return [sum(signs),-sum(signs),0]


def direct_rank():
    # Independent from the degree-by-degree polynomial rewriting in the receipt.
    from A0016_finite_model import frame, monomials, quadrics
    seed = data("A0016-finite-model.json")["seed"]
    quads = [[k for k,v in q.items() if v%2] for q in quadrics(frame(seed))]
    coordinate = {m:i for i,m in enumerate(monomials(8))}
    pivots = {}
    for m in monomials(6):
        for quad in quads:
            row = sum(1<<coordinate[m+k] for k in quad)
            while row and (pivot:=row.bit_length()-1) in pivots:
                row ^= pivots[pivot]
            if row:
                pivots[row.bit_length()-1]=row
    assert len(pivots)==len(coordinate)==12870
    return dict(field=2, rows=len(monomials(6))*len(quads), columns=len(coordinate),
                direct_rank_lower_bound_over_Q=len(pivots))


def check(full):
    hashes=digest_map()
    assert hashes==data("A0016-manifest.json")
    catalog=data("A0016-primary-sources.json")
    online=data("A0016-source-recheck.json")
    assert len(catalog)==len(online)==29
    assert len({x["arxiv"] for x in catalog})==29
    for item in catalog:
        assert item["pdf_url"]=="https://arxiv.org/pdf/"+item["arxiv"]
        assert online[item["arxiv"]]==item["pdf_sha256"] and len(item["pdf_sha256"])==64
    assert data("A0016-residues.json")["apex"]["worst_horizontal_word_tip_exponent"]==7
    assert data("A0016-cartan.json")["graded_duality"]["homogeneous_Cartan_degree_six_dimension"]==674817
    assert data("A0016-angular-face.json")["uncontracted_face_probes"][0]["residue"]=="1/4950"
    assert data("A0016-cubic-face.json")["angular_moment_unit_normalization"]=="1/490"
    assert data("A0016-finite-model.json")["finite_complex_coefficient_dimension"]==112640
    free=data("A0016-finite-koszul.json")
    assert free["rational_bidegrees_forced_by_Euler"]
    assert free["by_lambda_degree"]==[1,11,98,583,583,98,11,1]
    strict=data("A0003-pentagon.json")
    assert list(map(str,strict["reference_invariance"]))==["16307453952"]*2
    assert Fraction(data("A0003-angular.json")["angular_projection"])==Fraction(-2**34,7)
    grades=[(L,j) for L in range(3) for j in range(4) if 3*L+2*j==6]
    assert grades==[(0,3),(2,0)] and all(9*L+6*j==18 for L,j in grades)
    report=dict(pinned_inputs=len(hashes),pinned_versioned_PDFs=len(catalog),
                allowed_loop_and_beta_grades=grades,strict_opposite_doubled_volume_traces=volume(),
                offline_generators_replayed=[],full_two_loop_measurements=0)
    if full:
        for script,receipt in TESTS.items():
            args={"finite_model":["2"],"finite_koszul":["3"]}.get(script,[])
            cmd=[sys.executable,"-X","utf8","-B",str(WORK/f"A0016_{script}.py"),*args]
            child=run(cmd,cwd=TRACK,check=True,capture_output=True,
                      env={**os.environ,"PYTHONDONTWRITEBYTECODE":"1"})
            assert json.loads(child.stdout)==data(f"A0016-{receipt}.json")
            report["offline_generators_replayed"].append(script)
        report["independent_uncompressed_Macaulay"]=direct_rank()
    return report


if __name__=="__main__":
    if any((p/x).is_file() for p in (TRACK,TRACK.parent) for x in ("STOP","PAUSE")):
        raise SystemExit("Track control active")
    mode=sys.argv[1] if len(sys.argv)>1 else "check"
    if mode not in ("manifest","check","replay"):
        raise SystemExit("Use manifest, check, or replay")
    print(json.dumps(digest_map() if mode=="manifest" else check(mode=="replay"),indent=2))
