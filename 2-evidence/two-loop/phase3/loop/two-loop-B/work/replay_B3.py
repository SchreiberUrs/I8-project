"""Non-numerical replay of the regulated classical CJS Ward certificate.
Use --record to write the fixed track-B receipt. Otherwise all inputs are
read-only, the receipt is independently checked, and no network is used.
"""
from hashlib import file_digest
from pathlib import Path
import json,sys
import B3_dimension as dimension
import B3_ward_basis as ward
import B3_fierz as fierz
import B3_flux_sector as flux
import B3_projected as projected
import B3_rotation as rotation
import B3_open_fierz as open_fierz
import B3_fermion_basis as fermion
WORK=Path(__file__).resolve().parent
TRACK=WORK.parent
RECEIPT=WORK/"B3-certificate.json"
def digest(path):
    with path.open("rb") as f:
        return file_digest(f,"sha256").hexdigest()
def main():
    if not __debug__:
        raise RuntimeError("Assertions must be enabled.")
    if sys.argv[1:] not in ([],["--record"]):
        raise SystemExit("Use no arguments or --record.")
    checks={}
    for label,op in (("quasi_space",dimension.main),("cubic_and_M2",ward.main),
                     ("Fierz_completeness",fierz.strict_fierz),("literal_flux",flux.main),
                     ("projected",projected.main),("four_gravitational_spinor_slots",fermion.main),
                     ("CS_rotation",rotation.main),("constant_ghost",open_fierz.main)):
        checks[label]=op()
    files=sorted(WORK.glob("B3_*.py"))+[WORK/"B2_charge_bridge.py",Path(__file__).resolve()]
    sources={n:digest(TRACK/n) for n in ("inbox/INSTR-B-0003.md","outbox/REPORT-B-0002.md")}
    notes={p.name:digest(p) for p in sorted((TRACK/"outbox").glob("NOTE-B-0003-*.md"))}
    paper_sha={
       "https://arxiv.org/pdf/hep-ph/0503129":"d9ece0ebe6f58c1b977bc9cfb6d92951b0e73f2e1e5ba54aa4967e743a322415",
       "https://arxiv.org/pdf/hep-th/0404053":"9ff48805c60023805b33055f120fc9c06dce34de8337e80fe02a62d7e43a89c0",
       "https://arxiv.org/pdf/1606.08171v2":"966b5b5b0be92a69d51e44cefa18876c2ce56adb7e3242aef42f213756e9ef16",
       "https://arxiv.org/pdf/0901.4860":"50610a992883dfacd8994c38e8fc84b7d5bd3bf7dea13add6818903d9dba6411"}
    cert=dict(instruction="INSTR-B-0003",checks=checks,script_sha256={p.name:digest(p) for p in files},
              local_inputs_sha256=sources,notes_sha256=notes,paper_sha256=paper_sha)
    if sys.argv[1:]==["--record"]:
        if any((r/c).exists() for r in (TRACK,TRACK.parent) for c in ("STOP","PAUSE")):
            raise RuntimeError("Control file present.")
        RECEIPT.write_text(json.dumps(cert,indent=2)+"\n",encoding="utf-8")
    assert cert==json.loads(RECEIPT.read_bytes())
    print("PASS: cubic i/6; projected quartic i/6; literal quartic i/4; CS affine 1; ghost trace -eps/4+eps^2/2.")
    print("PASS: strict local xi psi^3, 47185920 entries; strict complete Fierz swap, 1048576 entries.")
if __name__=="__main__":
    main()
