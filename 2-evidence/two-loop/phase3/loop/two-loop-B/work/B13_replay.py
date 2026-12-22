"""Rebuild or verify the B13 exact certificates. Default operation is read only."""
import argparse
from hashlib import sha256
from importlib import import_module
import json
from pathlib import Path
from urllib.request import Request, urlopen

WORK = Path(__file__).resolve().parent
TRACK = WORK.parent
ROOT = TRACK.parent.parent
BLOCKS = ("routing","modular","cusp","soft_cut","twists","radion","independent")
PROOFS = ("B13-mathematics.md","B13-cut-and-radion.md")
MANIFEST = WORK/"B13-manifest.json"
ARCHIVE = ROOT/"work"/"audit-two-loop-strategy"/"literature"
REMOTE = {
    "https://arxiv.org/pdf/2110.06237v2": [1107862,"2dc7c5fddf0fe32dba5400f3b6e6109e7e03fa86db1250aa9c877f0a69532a50"],
    "https://arxiv.org/pdf/0801.0322v1": [559506,"b3e9c8f10444ba6f98400710c723cb44004cfd90ff80ec47b4f3e4e5777bd680"],
}
LOCAL_PDF = {
    "https://people.mpim-bonn.mpg.de/zagier/files/rankin-selberg/fulltext.pdf":"Zagier.pdf",
    "https://arxiv.org/pdf/hep-th/9707134v3":"Russo-Tseytlin.pdf",
}
INPUTS = ("loop/PROTOCOL.md", "loop/two-loop-B/inbox/INSTR-B-0013.md",
          "loop/two-loop-B/outbox/REPORT-B-0009.md","loop/two-loop-B/outbox/REPORT-B-0010.md",
          "work/two-loop-strategy/TWO-LOOP-PROOFS.md","work/two-loop-strategy/TWO-LOOP-STRATEGY.md",
          "work/two-loop-strategy/verify_circle_flags.py","work/audit-two-loop-strategy/AUDIT-two-loop-strategy.md",
          "work/audit-two-loop-strategy/audit_periods.py")


def encode(value):
    return (json.dumps(value,indent=2,sort_keys=True,ensure_ascii=True)+"\n").encode("utf-8")


def record(path):
    data = path.read_bytes()
    return [len(data),sha256(data).hexdigest()]


def exact_file(path,data,build):
    if build and not path.exists():
        with path.open("xb") as stream:
            stream.write(data)
    if path.read_bytes()!=data:
        raise SystemExit("Content mismatch in "+str(path))
    return [len(data),sha256(data).hexdigest()]


def reference_stream(url):
    request = Request(url,headers={"User-Agent":"I8-research/1.0 (reference checksum)"})
    h = sha256()
    size = 0
    with urlopen(request,timeout=30) as response:
        while chunk := response.read(1<<17):
            if not size and not chunk.startswith(b"%PDF"):
                raise ValueError("Expected a PDF stream at "+url)
            size += len(chunk)
            h.update(chunk)
    return [size,h.hexdigest()]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build",action="store_true",help="create missing receipts inside this track")
    parser.add_argument("--online",action="store_true",help="stream the two external versioned references and verify their digests")
    args = parser.parse_args()
    results = {}
    for name in BLOCKS:
        receipt = WORK/("B13-"+name+".json")
        value = import_module("B13_"+name).certificate()
        results[receipt.name] = exact_file(receipt,encode(value),args.build)
    source_names = ["B13_"+k+".py" for k in BLOCKS]+["B13_replay.py",*PROOFS]
    related = list(INPUTS)+[f"loop/two-loop-B/outbox/NOTE-B-0013-{i}.md" for i in range(1,5)]
    references = dict(REMOTE)
    for url,name in LOCAL_PDF.items():
        references[url] = record(ARCHIVE/name)
    if args.online:
        for url,expected in REMOTE.items():
            if reference_stream(url)!=expected:
                raise SystemExit("Reference mismatch at "+url)
    value = {"schema":"B13-1","arithmetic":"exact integers, rational coefficients and specified formal periods",
             "source_files":{name:record(WORK/name) for name in source_names},
             "certificates":results,"project_inputs":{p:record(ROOT/p) for p in related},
             "reference_size_and_SHA256":references,
             "command":"python -B B13_replay.py","external_check":"python -B B13_replay.py --online"}
    size,digest = exact_file(MANIFEST,encode(value),args.build)
    print(f"Verified {len(results)} regenerated certificates, {len(source_names)} source/proof files, "
          f"{len(related)} project inputs, {len(references)} reference pins. Manifest {size} bytes SHA256 {digest}.")
    if args.online:
        print("Streamed both additional versioned PDFs and matched their pins without writing a copy.")


if __name__ == "__main__":
    main()

