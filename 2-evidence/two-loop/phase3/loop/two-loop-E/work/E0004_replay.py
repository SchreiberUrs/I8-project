"""Replay the nilpotence-free UV count and the calibrated tree ghost test.

Run with -B. --online additionally hashes versioned papers in memory.
--capture creates the first receipts after all exact checks and downloads pass.
"""
import argparse
import json
import os
import platform
import subprocess
import sys

from E0001_replay import E,HERE,LOOP,ROOT,digest,entries,json_bytes
import E0002_replay as source_reader
from E0003_replay import ORIGINS

CHECKS=["E0004_uv.py","E0004_faces.py","E0004_plucker.py","E0004_fierz.py",
        "E0004_rotation.py","E0004_barred.py","E0004_h0.py","E0004_trace.py"]
DEPS=["E0004_replay.py","E0001_cubic.py","E0001_replay.py","E0002_replay.py",
      "E0002_pin.py","E0002_flag.py","E0002_ghost.py","E0002_ghost_jets.py",
      "E0003_contact.py","E0003_engine.py","E0003_r3.py","E0003_sources.py",
      "E0003_sewn.py","E0003_replay.py"]
PAPERS={
    "pdf/1212.5175v2":"(2.29)-(2.36), §§3.3-3.4 and 4; cubic graph and r-conversion counts",
    "src/1212.5175v2":"shared-chain splitting, footnote 20, regulator, exact b (2.30) and L (2.31)",
    "pdf/1412.5983v3":"§§3.1,4.1-4.3, (4.11), final regularized bound and Appendix C",
    "src/1412.5983v3":"outer derivatives and the distinct unconverted and converted bounds",
    "pdf/0912.1814v2":"vector shift, printed Killing branch and pole homotopy, §§3-4",
    "src/0912.1814v2":"compare printed r0 ghost primitive and derivative of the dual source",
    "pdf/1001.0112v1":"canonical source, (3.5)-(3.11); Appendix A barred derivative of the vector",
    "src/1001.0112v1":"compare last expression in (A.6) and first explicit R2 gamma expression",
    "pdf/1105.0127v3":"projective resolution and exceptional flag; canonical volume divisor",
    "pdf/hep-th/0201151v4":"polynomial zero-mode cohomology, duality, (4.21) and (4.24)-(4.25)",
    "pdf/hep-th/9802162v2":"field-theory unitarity computation of the two-loop four-particle amplitude",
}
CERT=HERE/"E0004-certificate.json"
MANIFEST=HERE/"E0004-inputs.json"


def calculate():
    out={}
    for name in CHECKS:
        p=subprocess.run([sys.executable,"-B",str(HERE/name)],cwd=HERE,capture_output=True,text=True)
        if p.returncode:
            raise RuntimeError(name+"\n"+p.stderr)
        out[name]=json.loads(p.stdout)
    return out


def primary():
    old=source_reader.SOURCES
    try:
        source_reader.SOURCES=PAPERS
        return source_reader.sources()
    finally:
        source_reader.SOURCES=old


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--capture",action="store_true")
    parser.add_argument("--online",action="store_true")
    args=parser.parse_args()
    copies=[HERE/"E0003_inputs"/name for name in ORIGINS]
    deps=copies+[HERE/name for name in CHECKS+DEPS]
    results=calculate()
    if args.capture:
        if CERT.exists() or MANIFEST.exists():
            raise RuntimeError("Receipts already exist.")
        original=[LOOP/ORIGINS[p.name]/"work"/p.name for p in copies]
        assert all(a.read_bytes()==b.read_bytes() for a,b in zip(copies,original))
        context=[E/"inbox/INSTR-E-0004.md",E/"outbox/REPORT-E-0002.md",E/"outbox/REPORT-E-0003.md",
                 LOOP/"two-loop-C/outbox/REPORT-C-0004.md",LOOP/"two-loop-C/outbox/REPORT-C-0006.md",
                 ROOT/"work/fable/ck-measure/fable-ck-measure/REPORT-ck-measure.md",
                 ROOT/"work/paper3/src/sec-setting.tex",ROOT/"work/paper3/src/sec-equation.tex",
                 E/"outbox/NOTE-E-0002-3.md",E/"outbox/NOTE-E-0002-5.md"]
        context.extend(sorted((E/"outbox").glob("NOTE-E-0004-*.md")))
        payload=json_bytes(results)
        from E0003_sewn import flint,np
        record=dict(schema=1,certificate_sha256=digest(payload),computational_inputs=entries(deps),
                    frozen_originals_at_capture=entries(original),context_at_capture=entries(context),
                    runtime=dict(python=platform.python_version(),python_flint=flint.__version__,numpy=np.__version__),
                    primary_sources=primary(),
                    other_source="https://doi.org/10.1103/PhysRev.118.838")
        for path,content in [(CERT,payload),(MANIFEST,json_bytes(record))]:
            stage=path.with_suffix(".pending")
            with stage.open("xb") as dest:
                dest.write(content)
            os.replace(stage,path)
    data=json.loads(MANIFEST.read_bytes())
    assert entries(deps)==data["computational_inputs"]
    assert digest(CERT.read_bytes())==data["certificate_sha256"]
    assert results==json.loads(CERT.read_bytes())
    if args.online:
        assert primary()==data["primary_sources"]
    print(json.dumps(dict(replay="passed",exact_programs=len(CHECKS),computational_input_hashes=len(deps),
        versioned_primary_inputs=len(PAPERS),online_recheck=args.online,
        certificate_sha256=data["certificate_sha256"],manifest_sha256=digest(MANIFEST.read_bytes()))))


if __name__=="__main__":
    main()
