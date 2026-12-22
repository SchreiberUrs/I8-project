import json
from pathlib import Path
from independent import ROOT
from compare import alert
r=ROOT/"receipts"
for i in (0,40,80,120,160):
    slow=json.loads((r/f"exact-{i}.json").read_text());fast=json.loads((r/f"packed-{i}.json").read_text())
    for o,(l,h) in enumerate(zip(slow["weights"],fast["weights"])):
        for row,(a,b) in enumerate(zip(l,h)):
            if a!=b:alert("exact pilot",dict(index=i,orientation=o+1,row=row,scalar=a,packed=b))
    assert fast["sha256_mod"]==slow["sha256_mod"]
    print(i,slow["cpu"],fast["cpu"],"524 exact rationals equal")

