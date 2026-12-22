"""Track E5 replay. --online streams primary sources; --capture creates receipts once."""
import argparse
import json
import os
import subprocess
import sys
from E0001_replay import E,HERE,LOOP,ROOT,digest,entries,json_bytes
import E0002_replay as source_reader
from E0003_replay import ORIGINS

CHECKS=["E0005_external.py","E0005_paths.py","E0005_symbols.py","E0005_jets.py","E0005_planar.py",
        "E0005_sectors.py","E0005_units.py","E0005_gravitons.py","E0005_forests.py","E0005_verify.py"]
DEPS=["E0005_replay.py","E0004_uv.py","E0004_faces.py","E0004_plucker.py","E0004_barred.py",
      "E0003_contact.py","E0003_sources.py","E0003_engine.py","E0003_r3.py",
      "E0003_replay.py","E0002_replay.py","E0001_replay.py"]
PAPERS={"pdf/1212.5175v2":"original CK operators, (2.29)-(2.34), cubic placement, §3.4, proper time and UV count",
        "src/1212.5175v2":"source of b1 and b2 (2.30) and L^(p) antisymmetry (2.31)",
        "pdf/1412.5983v3":"comparison with the published normal-row and UV estimates",
        "pdf/1001.0112v1":"canonical scalar BV field parity, cubic, quartic and source terms",
        "pdf/2305.19898v1":"physical graviton and three-form wave (4.30)",
        "pdf/1105.0127v3":"incidence resolution and Spin orbits of eleven-dimensional pure spinors"}
CERT=HERE/"E0005-certificate.json";MANIFEST=HERE/"E0005-inputs.json"


def sources():
    original=source_reader.SOURCES
    try:
        source_reader.SOURCES=PAPERS
        return source_reader.sources()
    finally:
        source_reader.SOURCES=original


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--capture",action="store_true")
    ap.add_argument("--online",action="store_true")
    opt=ap.parse_args()
    checks={}
    for name in CHECKS:
        p=subprocess.run([sys.executable,"-B",str(HERE/name)],cwd=HERE,capture_output=True,text=True)
        if p.returncode: raise RuntimeError(name+"\n"+p.stderr)
        checks[name]=json.loads(p.stdout)
    deps=[HERE/n for n in DEPS+CHECKS]+[HERE/"E0003_inputs"/n for n in ORIGINS]
    if opt.capture:
        if CERT.exists() or MANIFEST.exists(): raise RuntimeError("Existing immutable receipt.")
        ctx=[E/"inbox/INSTR-E-0005.md",E/"outbox/REPORT-E-0004.md",HERE/"E0004-certificate.json",
             ROOT/"work/fable/ck-measure/fable-ck-measure/REPORT-ck-measure.md",
             LOOP/"two-loop-C/outbox/REPORT-C-0004.md",LOOP/"two-loop-C/outbox/REPORT-C-0008.md",
             LOOP/"two-loop-C/work/C0004_ckb.py",LOOP/"two-loop-C/work/C0004_bghost.py",
             LOOP/"two-loop-C/work/C0005_bcheck.py",LOOP/"two-loop-C/work/C0005_sfcalc.py",
             ROOT/"work/paper3/src/sec-setting.tex",ROOT/"work/paper3/src/sec-equation.tex"]
        ctx.extend(sorted((E/"outbox").glob("NOTE-E-0005-*.md")))
        payload=json_bytes(checks)
        rec=dict(schema=1,certificate_sha256=digest(payload),computational_inputs=entries(deps),
                 context_at_capture=entries(ctx),primary_sources=sources(),
                 external_theorem="https://doi.org/10.1103/PhysRev.118.838")
        for path,body in [(CERT,payload),(MANIFEST,json_bytes(rec))]:
            stage=path.with_suffix(".pending")
            with stage.open("xb") as h: h.write(body)
            os.replace(stage,path)
    rec=json.loads(MANIFEST.read_bytes())
    assert checks==json.loads(CERT.read_bytes()) and entries(deps)==rec["computational_inputs"]
    assert digest(CERT.read_bytes())==rec["certificate_sha256"]
    if opt.online: assert sources()==rec["primary_sources"]
    print(json.dumps(dict(replay="passed",exact_programs=len(CHECKS),local_input_hashes=len(deps),
        versioned_primary_inputs=len(PAPERS),online_recheck=opt.online,
        certificate_sha256=rec["certificate_sha256"],manifest_sha256=digest(MANIFEST.read_bytes()))))


if __name__=="__main__":
    main()
