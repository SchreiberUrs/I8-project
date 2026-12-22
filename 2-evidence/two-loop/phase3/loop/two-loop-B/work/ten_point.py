"""Apply the ordinary ten-leg separator to one counterterm insertion at r=18."""
from collections import Counter
from fractions import Fraction
from itertools import combinations
from pathlib import Path
from zipfile import ZipFile
from io import BytesIO
import gzip
import hashlib
import json

TRACK=Path(__file__).resolve().parents[1]
RELEASE=TRACK.parents[2]/"I8"
PACK=RELEASE/"2-evidence/order-three-code/certificates.zip"

def read(archive,name):
    data=archive.read(name)
    return json.loads(gzip.decompress(data) if name.endswith(".gz") else data)

def select():
    labels=tuple(range(10))
    counts=Counter()
    upper=[]
    lower=[]
    for n in (2,3,4,5):
        for left in combinations(labels,n):
            right=tuple(i for i in labels if i not in left)
            if n==5 and left>right:
                continue
            for weight in (0,18):
                daughters=((len(left)+1,weight),(len(right)+1,18-weight))
                # Appendix B: each even arity misses the target by parity.
                if any(m%2==0 for m,_ in daughters):
                    counts['parity']+=1
                    continue
                # At the extremal weight the full daughter coefficient is
                # polynomial in the dual directions (Appendix A). Its degree
                # is (2+r-(3m-7))/2. The two degrees sum to zero.
                twice=[2+r-(3*m-7) for m,r in daughters]
                assert sum(twice)==0
                if min(twice)<0:
                    counts['negative_degree']+=1
                    continue
                assert twice==[0,0]
                counts['balanced']+=1
                (upper if (3,0) in daughters else lower).append([left,right,weight])
    assert counts=={'parity':492,'negative_degree':465,'balanced':45}
    assert len(upper)==45 and not lower
    return counts,lower

def main():
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    counts,lower=select()
    with ZipFile(PACK) as archive:
        with ZipFile(BytesIO(archive.read("certificates/order3-centered-separation/order3-centered-separation.zip"))) as sep:
            tests=read(sep,"morning-affine-tests.json.gz")["rows"]
            relative=read(sep,"morning-fixed-matrix.json.gz")["n"]
            calibration=read(sep,"compact-fixed-reference-tests.json")
        with ZipFile(BytesIO(archive.read("certificates/order3-diagnostics/D2-audit.zip"))) as d2:
            weights={int(i):int(v) for i,v in read(d2,"d2-all-upper.json")["weights"]}
            dual=read(d2,"d2-source-only-dual.json")
            lifted=read(d2,"d2-section-columns.json")["primitive_constraint_columns"]
    a=[sum(weights.get(row["row"],0)*row["coeff"][j] for row in tests) for j in range(262)]
    assert a==list(map(int,dual["raw_integer_covector"]))
    assert len(relative)==262 and all(len(row)==419 for row in relative)
    assert all(sum(z*x for z,x in zip(a,col))==0 for col in zip(*relative))
    assert len(lifted)==len(tests) and all(len(row)==11 for row in lifted)
    assert all(sum(weights.get(row["row"],0)*Fraction(v) for row,v in zip(tests,col))==0 for col in zip(*lifted))
    # Positive control authenticates the orientation and coordinate order.
    A=Fraction(sum(z*int(x) for z,x in zip(a,calibration["positive_numerators"])),int(calibration["positive_denominator"]))
    assert A==int(dual["value"])
    digest=hashlib.sha256(str(A).encode("ascii")).hexdigest()
    assert digest=="c406634df10698e96a124fabbbd43597836eec2ec05fb922325782b814a839b1"
    # The lower column consists of the balanced non-upper sewings. Their
    # index set is empty separately for each first-order seed.
    zeros=[sum(lower,0) for _ in a]
    reads=[sum(y*z for y,z in zip(a,zeros)) for _ in range(2)]
    assert reads==[0,0]
    print(json.dumps(dict(assignments=counts,lower_cuts=lower,lower_rows=len(zeros),
        basis_reads=reads,annihilated=[419,11],positive_control_sha256=digest),indent=2))
if __name__=="__main__":
    main()
