"""Replay the eighteen rational contractions and four weighted equalities without external dependencies."""
from fractions import Fraction as F
from pathlib import Path
import gzip,json
p=Path(__file__).resolve().parent
r=json.loads((p/"current.json").read_text(encoding="utf-8-sig"))
s=json.loads((p/"short-results.json").read_text(encoding="utf-8-sig"))
with gzip.open(p/"short-trace-rows.json.gz","rt") as f:a=json.load(f)
n=list(map(int,r["nums"]));d=int(r["den"])
assert len(a)==18 and all(len(row)==len(n) for row in a)
values=[F(-sum(x*y for x,y in zip(row,n)),8*d) for row in a]
assert values==list(map(F,s["trace"]))
out=[sum(F(y)*values[j] for j,y in t["weights"]) for t in s["tests"]]
assert out==list(map(F,["-108/7","-72/5","108/7","-108/35"]))
assert [F(t)/720 for t in r["strict_flux_raw"]]==list(map(F,s["flux"]))
print(*out,"; flux",*s["flux"])
