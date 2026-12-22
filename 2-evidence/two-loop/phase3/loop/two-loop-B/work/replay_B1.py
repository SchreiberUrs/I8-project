"""Replay the track-B calculation and check the frozen receipt unless --record is given."""
from pathlib import Path
from hashlib import sha256, file_digest
from contextlib import redirect_stdout
import io
import json
import sys
import four_point
import gram_check
import superspace_rank
import ten_point

WORK=Path(__file__).resolve().parent
TRACK=WORK.parent
PUBLIC=ten_point.RELEASE
RECEIPT=WORK/"B1-certificate.json"
INPUTS=[
    "1-papers/src/order-two/main.tex","1-papers/src/order-two/appendices/first-order.tex",
    "1-papers/src/order-two/appendices/classical.tex","1-papers/src/order-three/main.tex",
    "1-papers/src/order-three/component.tex","1-papers/src/order-three/length.tex",
    "1-papers/src/order-three/sewing.tex","1-papers/src/order-three/symbol.tex",
    "1-papers/src/order-three/superspace.tex","2-evidence/order-three-code/certificates.zip",
    "2-evidence/two-loop/chi9-seven/CHI9-SEVEN.md","2-evidence/two-loop/gateA/GATE-A2.md",
    "2-evidence/two-loop/LIT-PHASE2.md","2-evidence/supplementary/first-order/FIRST-ORDER.md",
    "2-evidence/CLAIMS.yaml",
]
URLS={
    "https://arxiv.org/pdf/hep-th/9802162":"33ce05e674af3264599514a2e835b4e502a64e1d5512133be67c6610c89f887c",
    "https://arxiv.org/pdf/hep-th/0002241":"c492b7c3c0b7b730803dfa27fb88f766d3eef22e5e50666b4184883f6de98eec",
    "https://arxiv.org/pdf/1105.6087":"c85c3c15c9ded4d0eea2fcf8b67bbddf07c3b0ceeaa592e3f1e4d06e8ee5777f",
}
def hashfile(p):
    with p.open("rb") as src:
        return file_digest(src,"sha256").hexdigest()
def capture(function):
    output=io.StringIO()
    with redirect_stdout(output):
        function()
    return output.getvalue()
def main():
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    gram_checks=sum(gram_check.check(*case) for case in ((3,4,5),(5,12,13)))
    assert gram_checks==540
    # The script admits only one fixed output path in its own track.
    cert=dict(four_point=capture(four_point.verify).strip(),four_point_rank=json.loads(capture(superspace_rank.main)),
              gram_component_checks=3*gram_checks,ten_point=json.loads(capture(ten_point.main)),
              external_sha256=URLS,release_sha256={name:hashfile(PUBLIC/name) for name in INPUTS},
              instruction_sha256=hashfile(TRACK/"inbox/INSTR-B-0001.md"),
              script_sha256={name:hashfile(WORK/name) for name in
                 ("four_point.py","gram_check.py","superspace_rank.py","ten_point.py","replay_B1.py")})
    if sys.argv[1:]==["--record"]:
        if any((root/control).exists() for root in (TRACK,TRACK.parent) for control in ("STOP","PAUSE")):
            raise RuntimeError("A control file is present.")
        RECEIPT.write_text(json.dumps(cert,indent=2)+"\n",encoding="utf-8")
    elif sys.argv[1:]:
        raise SystemExit("Use no argument for verification, or --record to refresh the receipt.")
    assert cert==json.loads(RECEIPT.read_bytes())
    print("PASS: two four-point directions, 1620 independent Gram comparisons, 430 exact upper annihilations, ten-point reads (0, 0).")
if __name__=="__main__":
    main()
