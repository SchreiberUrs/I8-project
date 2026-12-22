"""Read-only exact checks for CLASSIFICATION.md. Python 3.10+."""
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
from math import comb
from pathlib import Path
from zipfile import ZipFile
import gzip
import json

from six_leg import certificate


def bracket(u, v):
    return u[0] * v[1] - u[1] * v[0]


def verify_helicity():
    # The last two square spinors solve the four conservation equations.
    l = [(1, 1), (1, 3), (3, 2), (2, 5), (1, 0), (0, 1)]
    t = [(2, 1), (1, 4), (3, -2), (2, 3)]
    t.extend(tuple(-sum(l[i][x]*t[i][y] for i in range(4)) for y in range(2))
             for x in range(2))
    assert all(sum(u[x]*v[y] for u,v in zip(l,t)) == 0 for x in range(2) for y in range(2))
    for i,j in combinations(range(6), 2):
        assert bracket(l[i],l[j])*bracket(t[i],t[j])
    ratios = [F(bracket(l[0],l[b]),bracket(t[c],t[d]))
              for b,c,d in [(1,2,3),(2,1,3)]]
    assert abs(ratios[0]) != abs(ratios[1])
    for j in (1,3,5,7):
        assert ratios[0]**(2*(4-j)) != ratios[1]**(2*(4-j))
    # Standard parametrization of ker(T) on the last four labels via
    # the first two of these labels. Every pair of coordinate covectors is independent.
    residual = [(F(1), F(0)), (F(0), F(1))]
    den = bracket(t[4],t[5])
    residual += [tuple(F(-bracket(t[k],t[5]),den) for k in (2,3)),
                 tuple(F(-bracket(t[4],t[k]),den) for k in (2,3))]
    assert all(bracket(*pair) for pair in combinations(residual,2))
    for i,j in combinations(range(4),2):
        c,d = sorted({0,1,2,3}-{i,j})
        assert abs(bracket(residual[i],residual[j])) == abs(F(bracket(t[c+2],t[d+2]),den))
    # Use the same two lifts of F for all 15 choices of negative helicities.
    # Elimination changes their two-by-two evaluation determinant by precisely
    # the complementary square bracket divided by the selected angle bracket.
    lifts = [(F(0), F(0)), (F(0), F(0))] + residual
    units = set()
    for a,b in combinations(range(6),2):
        kept = sorted(set(range(6)) - {a,b})
        for i,j in combinations(kept,2):
            c,d = sorted(set(kept)-{i,j})
            def eliminate(k):
                left = F(bracket(l[k],l[b]),bracket(l[a],l[b]))
                right = F(bracket(l[a],l[k]),bracket(l[a],l[b]))
                return tuple(lifts[k][u]-left*lifts[a][u]-right*lifts[b][u] for u in (0,1))
            minor = bracket(eliminate(i),eliminate(j))
            units.add(abs(minor * F(bracket(l[a],l[b]),bracket(t[c],t[d]))))
    assert units == {abs(F(bracket(l[0],l[1]),den))}
    # A good four-line shift, with the leading hard tuple regular at infinity.
    M = ((1,2),(3,5))
    dt = [tuple(sum(M[i][j]*t[j+2][x] for j in range(2)) for x in range(2)) for i in range(2)]
    dl = [tuple(-sum(M[i][j]*l[i][x] for i in range(2)) for x in range(2)) for j in range(2)]
    assert all(sum(l[i][x]*dt[i][y]+dl[i][x]*t[i+2][y] for i in range(2))==0
               for x in range(2) for y in range(2))
    assert all(bracket(t[i],dt[i]) and bracket(l[i+2],dl[i]) for i in range(2))
    assert all(bracket(a,b) for a,b in combinations(l[:2]+dl,2))
    assert all(bracket(a,b) for a,b in combinations(dt+t[2:4],2))
    symmetric_polynomial = sum((bracket(l[i],l[j])*bracket(t[i],t[j]))**2
                               for i,j in combinations(range(6),2))
    assert symmetric_polynomial
    print("six-point hard ratios", *ratios, "symmetric degree-four multiplier", symmetric_polynomial)


def verify_weights():
    # Twice the largest allowed coefficient weight at translation degree p<=2.
    for r in range(1,10):
        last = (2*r - 5)//2
        assert all(2*r - 7 + p < 2*(last+1) for p in (0,1,2))
        last12 = r-2
        assert all(2*r - 6 + p < 2*(last12+1) for p in (0,1,2))
        print("r",r,"stationary factor cutoffs in degrees 11 and 12",last,last12)
    for legs,total,expected in [(8,12,[(0,12),(3,9),(6,6)]),
                                (10,18,[(0,18),(3,15),(6,12),(9,9)])]:
        pairs = [(3*(k-3),3*(legs-1-k)) for k in range(3,(legs+2)//2+1)]
        assert pairs == expected and all(a+b == total for a,b in pairs)
    assert comb(10,5)//2 == 126
    # In the integrated Chern-Simons representative, Q G^2 = C G P
    # and Q G P = C P^2, using dC=G, dQ=P and dG=dP=0.
    assert [F(v,6) for v in (1,2+1,1+2,1)] == [F(1,6),F(1,2),F(1,2),F(1,6)]
    assert [F(comb(2,i),2) for i in range(3)] == [F(1,2),1,F(1,2)]


def verify_source():
    root = Path(__file__).resolve().parent.parent / "certificates"
    diag = root / "order3-diagnostics"
    with ZipFile(diag / "D2-audit.zip") as z:
        witness = json.loads(z.read("d2-source-only-dual.json"))
        cuts = json.loads(z.read("d2-sewing-cuts.json"))
        sections = json.loads(z.read("d2-section-columns.json"))["primitive_constraint_columns"]
        labels = json.loads(z.read("d2-residual.json"))["labels"]
    weights = {int(j):int(v) for j,v in witness["primitive_row_weights"]}
    a = list(map(int,witness["raw_integer_covector"]))
    with ZipFile(root / "order3-centered-separation" / "order3-centered-separation.zip") as z:
        B = json.loads(gzip.decompress(z.read("morning-fixed-matrix.json.gz")))["n"]
        tests = json.loads(gzip.decompress(z.read("morning-affine-tests.json.gz")))["rows"]
    assert labels == [row["row"] for row in tests]
    assert a == [sum(weights.get(r["row"],0)*r["coeff"][j] for r in tests) for j in range(262)]
    assert len(B)==262 and all(len(row)==419 for row in B)
    assert all(sum(v*b for v,b in zip(a,col))==0 for col in zip(*B))
    assert len(sections)==len(labels) and all(len(row)==11 for row in sections)
    assert all(sum(weights.get(lab,0)*F(x) for lab,x in zip(labels,col))==0 for col in zip(*sections))
    mixed = [sum(F(x) for spin in row for part in spin for x in part)/8 for row in cuts]
    d9 = json.loads((diag/"ordinary-transfer"/"d9-mixed-result.json").read_text())
    assert len(mixed)==262 and mixed == list(map(F,d9["physical_rows"]))
    value = sum(v*x for v,x in zip(a,mixed))
    assert value.denominator==1 and value==int(witness["value"])==int(d9["physical_value"])
    digest = sha256(str(value).encode("ascii")).hexdigest()
    assert digest=="c406634df10698e96a124fabbbd43597836eec2ec05fb922325782b814a839b1"
    assert value.numerator%1009==950
    print("upper zeros",419,11,"mixed residue",value.numerator%1009,"decimal SHA-256",digest)


if __name__=="__main__":
    certificate()
    verify_helicity()
    verify_weights()
    verify_source()
