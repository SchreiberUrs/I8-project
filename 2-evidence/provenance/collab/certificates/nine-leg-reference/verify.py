"""Verify the published rational nine-leg solution against its entire identifying minor."""
import gzip,json,sys
from array import array
from fractions import Fraction
from pathlib import Path
p=Path(__file__).resolve().parent
read=lambda s:json.loads((p/s).read_text(encoding="utf-8-sig"))
a=read("current.json");s=read("selected-system.json");r,c=s["shape"]
with gzip.open(p/"selected-primitive-matrix.i64.gz","rb") as f:
    m=array("q");m.frombytes(f.read())
if sys.byteorder!="little":m.byteswap()
assert m.itemsize==8 and len(m)==r*c and len(a["words"])==len(a["nums"])==c
n=list(map(int,a["nums"]));d=int(a["den"])
for i,t in enumerate(s["rhs"]):
    b=Fraction(t)
    assert sum(x*y for x,y in zip(m[i*c:(i+1)*c],n))*b.denominator==d*b.numerator,i
assert [Fraction(t)/720 for t in a["strict_flux_raw"]]==[Fraction(-3,70),Fraction(-81,70)]
if "--minor" in sys.argv:
    from flint import nmod_mat
    M=nmod_mat([[x%1009 for x in m[i*c:(i+1)*c]] for i in range(r)],1009)
    assert int(M.det())==s["minor_mod1009"]==985
print(r,"integer numerator identities verified; flux",a["strict_flux_raw"],"over 720")
