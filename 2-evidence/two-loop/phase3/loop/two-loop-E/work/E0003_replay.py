"""Track E three-contact replay. Run -B; --online streams the pinned papers.
--capture creates new immutable receipts after all calculations have succeeded.
"""
import argparse
import json
import os
import subprocess
import sys
from E0001_replay import E,HERE,LOOP,ROOT,digest,entries,json_bytes
from E0002_replay import sources as fetch_versioned
import E0002_replay as source_reader

CHECKS=["E0003_contact.py","E0003_sources.py","E0003_engine.py","E0003_jacobi.py",
        "E0003_sewn.py","E0003_r3.py"]
PAPERS={
    "pdf/1001.0112v1":"canonical cubic and quartic, (2.1), (3.5)-(3.11), Appendices A and B",
    "src/1001.0112v1":"versioned source of A.6 and B.1-B.6",
    "pdf/1212.5175v2":"CK regulator, propagator, wave/loop sewing and source-complete comparison",
    "pdf/1606.08171v2":"component kinetic, Pauli, Chern-Simons, gauge transformations (2.1)-(2.9) and BV sources",
    "pdf/2305.19898v1":"Ben-Shahar and Guillen Harnad-Shnider wave coefficients, especially (4.31)",
    "pdf/0912.1814v2":"Cederwall singular Killing-vector primitive and regular representative, section 3.5",
    "pdf/1412.5983v3":"N-current forms in (4.4), compared with C0004 engine conventions"
}
MANIFEST=HERE/"E0003-inputs.json"
CERT=HERE/"E0003-certificate.json"
ORIGINS={
    "A0016_geometry.py":"two-loop-A","physical_gravitino_cut.py":"two-loop-A",
    "C0003_superfields.py":"two-loop-C","C0004_Tcheck.py":"two-loop-C",
    "C0006-phi-rational.json":"two-loop-C","C0011_contour.py":"two-loop-C"
}


def sources():
    old=source_reader.SOURCES
    try:
        source_reader.SOURCES=PAPERS
        return fetch_versioned()
    finally:
        source_reader.SOURCES=old


def calculate():
    values={}
    for name in CHECKS:
        p=subprocess.run([sys.executable,"-B",str(HERE/name)],cwd=HERE,
                         capture_output=True,text=True)
        if p.returncode:
            raise RuntimeError(name+"\n"+p.stderr)
        values[name]=json.loads(p.stdout)
    return values


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--capture",action="store_true")
    parser.add_argument("--online",action="store_true")
    args=parser.parse_args()
    copies=[HERE/"E0003_inputs"/n for n in ORIGINS]
    deps=copies+[HERE/n for n in CHECKS+["E0003_replay.py","E0001_replay.py","E0002_replay.py"]]
    results=calculate()
    if args.capture:
        if CERT.exists() or MANIFEST.exists():
            raise RuntimeError("An immutable receipt or manifest already exists.")
        originals=[LOOP/ORIGINS[p.name]/"work"/p.name for p in copies]
        assert all(a.read_bytes()==b.read_bytes() for a,b in zip(copies,originals))
        context=[E/"inbox/INSTR-E-0003.md",E/"outbox/REPORT-E-0002.md",
                 LOOP/"two-loop-C/outbox/REPORT-C-0003.md",LOOP/"two-loop-C/outbox/REPORT-C-0004.md",
                 LOOP/"two-loop-C/outbox/REPORT-C-0011.md",ROOT/"work/audit-C-contour/ALERT.md"]
        context.extend(sorted((E/"outbox").glob("NOTE-E-0003-*.md")))
        data=json_bytes(results)
        record=dict(schema=1,certificate_sha256=digest(data),computational_inputs=entries(deps),
                    original_copy_sources_at_capture=entries(originals),context_at_capture=entries(context),
                    primary_sources=sources())
        for target,payload in [(CERT,data),(MANIFEST,json_bytes(record))]:
            stage=target.with_suffix(".pending")
            with stage.open("xb") as f:
                f.write(payload)
            os.replace(stage,target)
    manifest=json.loads(MANIFEST.read_bytes())
    assert manifest["computational_inputs"]==entries(deps)
    assert digest(CERT.read_bytes())==manifest["certificate_sha256"]
    assert results==json.loads(CERT.read_bytes())
    if args.online:
        assert sources()==manifest["primary_sources"]
    print(json.dumps(dict(replay="passed",exact_programs=len(CHECKS),
        hashes_of_local_copies=len(copies),primary_sources=len(PAPERS),online_recheck=args.online,
        certificate_sha256=digest(CERT.read_bytes()),manifest_sha256=digest(MANIFEST.read_bytes()))))


if __name__=="__main__":
    main()
