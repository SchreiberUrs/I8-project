"""Check the two exact numerical legs of the physical separator against frozen inputs."""
from pathlib import Path
from fractions import Fraction as Q
import json
import gzip
import zipfile

HERE=Path(__file__).resolve().parent
C=HERE.parent
def read(packet,name):
    with zipfile.ZipFile(packet) as z:
        b=z.read(name)
        return json.loads(gzip.decompress(b) if name.endswith(".gz") else b)
def main():
    sep=C/"certificates/order3-centered-separation/order3-centered-separation.zip"
    d2=C/"certificates/order3-diagnostics/D2-audit.zip"
    dual=read(d2,"d2-source-only-dual.json")
    a=list(map(int,dual["raw_integer_covector"]))
    raw=read(sep,"local-data.json.gz")
    x=list(map(Q,raw["particular"]))
    source=[sum(Q(c)*v for c,v in zip(row,x) if c) for row in raw["binary"]]
    A=sum(q*y for q,y in zip(a,source))
    assert str(A)==str(dual["value"]) and A.denominator==1 and int(A)%1009==950
    r=[sum(q*c for q,c in zip(a,col) if c) for col in zip(*raw["binary"])]
    z=r[31]-r[32]+r[33]
    assert z%1009==654
    receipt=json.loads((C/"certificates/order3-H6/anatomy.json").read_bytes())
    assert r==list(map(int,receipt["raw_covector"])) and z==int(receipt["free_value"])
    assert receipt["exact_relative_zeros"]==419 and receipt["exact_unit_lift_zeros"]==11
    import soft_root
    ward=json.loads((HERE/"soft-root.json").read_bytes())
    for case in ward:
        mat=case["ward"]; m=case["m"]
        assert all(sum(row)==0 for row in mat)
        assert soft_root.rank_minor(mat)==case["ward_minor"]
        assert len(case["ward_minor"]["rows"])==m-1
    print("262-row rational source pairing mod 1009:",int(A)%1009)
    print("three-graph pullback mod 1009:",z%1009)
    print("cyclic upper zeros in imported H6 certificate:",419+11)
    print("soft-output Ward ranks:",[len(v["ward_minor"]["rows"]) for v in ward])
if __name__=="__main__":main()

