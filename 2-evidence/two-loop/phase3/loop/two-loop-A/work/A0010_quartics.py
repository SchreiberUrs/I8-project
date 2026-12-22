"""Independent replay of the mathematical portions of B1. Compare the
actual release hashes separately, as the release changed on Nov 18
after that historical receipt. This script writes no remote files."""
from pathlib import Path
import json,sys
from A0006_benchmark import controls
def main():
    controls();d=Path(__file__).resolve().parents[2]/'two-loop-B/work';sys.path.insert(0,str(d))
    import replay_B1 as B
    hist=json.loads(B.RECEIPT.read_bytes())
    obs=dict(four_point=B.capture(B.four_point.verify).strip(),
             four_point_rank=json.loads(B.capture(B.superspace_rank.main)),
             gram_component_checks=3*sum(B.gram_check.check(*x) for x in ((3,4,5),(5,12,13))),
             ten_point=json.loads(B.capture(B.ten_point.main)))
    assert all(hist[k]==v for k,v in obs.items())
    assert all(B.hashfile(d/k)==v for k,v in hist['script_sha256'].items())
    changed=[f for f,h in hist['release_sha256'].items() if B.hashfile(B.PUBLIC/f)!=h]
    return dict(historical_math_receipt_reproduced=True,gram_checks=obs['gram_component_checks'],
                ten_point=obs['ten_point'],later_release_files_with_different_hash=changed)
if __name__=='__main__':print(json.dumps(main(),indent=2))

