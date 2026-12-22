"""Reproduce Track E instruction 2. Use -B and optional --online.
--capture publishes initial receipts only. Third-party bytes are only streamed.
"""
import argparse
import hashlib
import json
import os
import subprocess
import sys
import urllib.request
from pathlib import Path

from E0001_replay import E, HERE, LOOP, ROOT, digest, entries, json_bytes

CHECKS = ["E0002_cutoff.py", "E0002_flag.py", "E0002_pin.py",
          "E0002_ghost.py", "E0002_ghost_jets.py"]
DEPS = [HERE / n for n in CHECKS + ["E0002_replay.py","E0001_replay.py","E0001_cubic.py"]]
DEPS.append(LOOP / "two-loop-A/work/A0016_geometry.py")
RECEIPT = HERE / "E0002-certificate.json"
MANIFEST = HERE / "E0002-inputs.json"
SOURCES = {
    "pdf/1212.5175v2": "Cederwall-Karlsson (2.25)-(2.36), (3.1)-(3.14), sections 3 and 4",
    "pdf/0912.1814v2": "Cederwall (2.9)-(2.14), section 3.5, (4.4)-(4.5)",
    "src/0912.1814v2": "versioned source, repeated j in (2.9); the displayed ghost lifts",
    "pdf/hep-th/0201151v4": "Berkovits (4.21), (4.24)-(4.25)",
    "pdf/1105.0127v3": "Movshev (41), Corollaries 24,25,31 and Proposition 27",
    "pdf/alg-geom/9508001v2": "Edidin-Graham section 4.1, Theorem 3",
    "pdf/hep-th/0101101v1": "Igarashi-Itoh-So, sections 2 and 3, pushforward conditional on UV QME",
    "pdf/0705.3160v4": "Brennecke-Duetsch, Theorem 7",
}


def sources():
    out = {}
    for path,scope in SOURCES.items():
        url = "https://arxiv.org/"+path
        sha = hashlib.sha256()
        size = 0
        with urllib.request.urlopen(url,timeout=25) as response:
            magic = response.read(5)
            assert magic == b"%PDF-" if path.startswith("pdf/") else magic[:2] == bytes([31,139])
            sha.update(magic)
            size += len(magic)
            for chunk in iter(lambda: response.read(65536), b""):
                sha.update(chunk)
                size += len(chunk)
        out[path] = dict(url=url,sha256=sha.hexdigest(),bytes=size,scope=scope)
    return out


def calculate():
    results = {}
    for name in CHECKS:
        run = subprocess.run([sys.executable,"-B",str(HERE / name)],cwd=HERE,
                             capture_output=True,check=True,text=True)
        results[name] = json.loads(run.stdout)
    return results


def context():
    paths = [E / "inbox/INSTR-E-0002.md", E / "outbox/REPORT-E-0001.md",
             ROOT / "work/paper3/src/sec-setting.tex", ROOT / "work/paper3/src/sec-equation.tex",
             ROOT / "work/audit-C-contour/ALERT.md",ROOT / "work/audit-C-contour/AUDIT-C-contour.md"]
    paths.extend((E / "outbox").glob("NOTE-E-0002-*.md"))
    paths.extend(LOOP / "two-loop-C/outbox" / name for name in
                 ["REPORT-C-0001.md","REPORT-C-0002.md","REPORT-C-0005.md",
                  "NOTE-C-0012-1.md","NOTE-C-0012-2.md"])
    return paths


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--capture",action="store_true")
    parser.add_argument("--online",action="store_true")
    args = parser.parse_args()
    results = calculate()
    if args.capture:
        if RECEIPT.exists() or MANIFEST.exists():
            sys.exit("Refusing to replace an existing receipt or manifest.")
        data = json_bytes(results)
        record = dict(schema=1,certificate_sha256=digest(data),computational_inputs=entries(DEPS),
                      context_at_capture=entries(context()),primary_sources=sources())
        for target,content in [(RECEIPT,data),(MANIFEST,json_bytes(record))]:
            stage = target.with_suffix(".pending")
            with stage.open("xb") as f:
                f.write(content)
            os.replace(stage,target)
    record = json.loads(MANIFEST.read_bytes())
    assert record["computational_inputs"] == entries(DEPS)
    assert record["certificate_sha256"] == digest(RECEIPT.read_bytes())
    assert results == json.loads(RECEIPT.read_bytes())
    if args.online:
        assert sources() == record["primary_sources"]
    print(json.dumps(dict(replay="passed",checks=len(CHECKS),scripts=CHECKS,
        certificate_sha256=record["certificate_sha256"],manifest_sha256=digest(MANIFEST.read_bytes()),
        pinned_primary_inputs=len(SOURCES),online_recheck=args.online)))


if __name__ == "__main__":
    main()
