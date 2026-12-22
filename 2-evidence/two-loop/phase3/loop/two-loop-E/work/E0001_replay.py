"""Replay Track E checks. PDF bytes go directly from HTTPS to SHA-256 in memory.

Run with -B. Default verifies the local scripts and receipts. --online also
rechecks the pinned public sources. --capture creates a new certificate and
manifest together in this script's directory, refusing to replace either.
"""
import argparse
import hashlib
import json
import os
import subprocess
import sys
import urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
LOOP = ROOT / "loop"
E = HERE.parent
CERT = HERE / "E0001-certificate.json"
MANIFEST = HERE / "E0001-inputs.json"
CHECKS = ("E0001_cubic.py", "E0001_top_tensor.py", "E0001_domain.py")
SOURCES = {
    "hep-th/0201151v4": "Berkovits (4.17), (4.20)-(4.25)",
    "0912.1814v2": "Cederwall (2.6)-(2.12), (3.9)-(3.13), (4.5), Appendix B",
    "1001.0112v1": "Cederwall (2.1)-(2.5), (3.2), (3.5)-(3.11)",
    "1212.5175v2": "Cederwall and Karlsson (2.19)-(2.36), (3.1), (3.6)-(3.14), (4.1)",
    "1105.0127v3": "Movshev (6), (41), Proposition 17 and Corollary 18",
    "2106.15640v1": "Eager and Hahner (3.11)-(3.24), (3.34)-(3.35), Tables II-III",
    "2111.01162v2": "Eager, Hahner, Saberi and Williams (3.68)-(3.70)",
    "2304.12371v2": "Hahner and Saberi (5.26)-(5.31), section 5.4.3",
    "1606.08171v2": "Michishita (2.1), (4.36), (5.1)",
    "0901.4860v1": "Cioroianu, Diaconu and Sararu (233), (245), (257), (263) and conclusions",
    "1804.06979v2": "Berkovits and Guillen (5.8)-(5.26), Appendix C",
    "1412.5983v3": "Karlsson (4.4a)-(4.4c)",
    "1703.05116v2": "Berkovits and Guillen (3.8), (3.20)-(3.21), section 4 and Appendix I",
    "2212.13653v1": "Guillen (3.28)-(3.30)",
    "2508.19748v2": "Guillen, dos Santos and Viana (3.24), (4.1), (4.16) and conclusions",
    "0705.3160v4": "Brennecke and Duetsch Theorem 7, (5.12), (5.48), (5.51)",
}


def digest(data):
    return hashlib.sha256(data).hexdigest()


def entries(paths):
    return {p.relative_to(ROOT).as_posix(): digest(p.read_bytes()) for p in paths}


def fetch_sources():
    metadata = {}
    for ident, scope in SOURCES.items():
        url = "https://arxiv.org/pdf/" + ident
        sha = hashlib.sha256()
        count = 0
        with urllib.request.urlopen(url, timeout=25) as stream:
            first = stream.read(5)
            if first != b"%PDF-":
                raise ValueError("Not a PDF at " + url)
            sha.update(first)
            count += len(first)
            while True:
                block = stream.read(65536)
                if not block:
                    break
                sha.update(block)
                count += len(block)
        metadata[ident] = dict(url=url, bytes=count, sha256=sha.hexdigest(), equations=scope)
    return metadata


def calculate():
    receipt = {}
    for name in CHECKS:
        proc = subprocess.run([sys.executable, "-B", str(HERE / name)], cwd=HERE,
                              check=True, capture_output=True, text=True)
        receipt[name] = json.loads(proc.stdout)
    return receipt


def json_bytes(value):
    return (json.dumps(value, indent=2, ensure_ascii=True) + "\n").encode("ascii")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--capture", action="store_true")
    parser.add_argument("--online", action="store_true")
    args = parser.parse_args()
    dependencies = [HERE / n for n in CHECKS] + [Path(__file__).resolve(),
                    LOOP / "two-loop-A" / "work" / "A0016_geometry.py"]
    if args.capture:
        if CERT.exists() or MANIFEST.exists():
            raise SystemExit("Certificate or manifest already exists.")
        background = [LOOP / "PROTOCOL.md", LOOP / "STEERING.md", LOOP / "DIGEST.md",
                      ROOT / "work" / "paper3" / "src" / "sec-setting.tex",
                      ROOT / "work" / "paper3" / "src" / "sec-equation.tex",
                      ROOT / "work" / "audit-paper3-g1" / "AUDIT-paper3-g1.md",
                      LOOP / "two-loop-A" / "outbox" / "REPORT-A-0016.md",
                      LOOP / "two-loop-A" / "outbox" / "NOTE-A-0016-6.md"]
        background += sorted((E / "inbox").glob("*.md"))
        background += sorted((LOOP / "two-loop-C" / "outbox").glob("*.md"))
        background += sorted((E / "outbox").glob("NOTE-E-0001-*.md"))
        # Finish all network and calculation steps before publishing either file.
        sources = fetch_sources()
        result = json_bytes(calculate())
        manifest = dict(schema=1, certificate_sha256=digest(result),
                        computational_inputs=entries(dependencies),
                        context_at_capture=entries(background), primary_sources=sources)
        for target, contents in ((CERT, result), (MANIFEST, json_bytes(manifest))):
            stage = target.with_suffix(".pending")
            with stage.open("xb") as f:
                f.write(contents)
            os.replace(stage, target)
    manifest = json.loads(MANIFEST.read_bytes())
    assert entries(dependencies) == manifest["computational_inputs"]
    assert digest(CERT.read_bytes()) == manifest["certificate_sha256"]
    assert json.loads(CERT.read_bytes()) == calculate()
    if args.online:
        assert fetch_sources() == manifest["primary_sources"]
    print(json.dumps(dict(replay="passed", checks=list(CHECKS),
                          certificate_sha256=manifest["certificate_sha256"],
                          manifest_sha256=digest(MANIFEST.read_bytes()),
                          primary_sources=len(manifest["primary_sources"]),
                          online_recheck=args.online)))


if __name__ == "__main__":
    main()
