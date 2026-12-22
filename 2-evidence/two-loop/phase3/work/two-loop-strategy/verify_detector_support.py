"""Certify minimality within the support of the published upper separating row."""
from fractions import Fraction
import gzip
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np


def row_reduce(data,p):
    a = np.array(data,dtype=np.int64) % p
    pivot_cols = []
    i = 0
    for j in range(a.shape[1]):
        indices = np.flatnonzero(a[i:,j])
        if not len(indices):
            continue
        k = i+int(indices[0])
        a[[i,k],:] = a[[k,i],:]
        a[i] = a[i]*pow(int(a[i,j]),-1,p)%p
        factors=a[:,j].copy()
        factors[i]=0
        a=(a-factors[:,None]*a[i])%p
        pivot_cols.append(j)
        i+=1
        if i==len(a):
            break
    return a,pivot_cols


def reduce_rational(q,p):
    x=Fraction(q)
    return (x.numerator%p)*pow(x.denominator%p,-1,p)%p


def primary():
    cert=Path(__file__).resolve().parents[3]/"I8/2-evidence/provenance/collab/certificates"
    with ZipFile(cert/"order3-centered-separation/order3-centered-separation.zip") as z:
        rows=json.loads(gzip.decompress(z.read("morning-affine-tests.json.gz")))["rows"]
    direct=cert/"order3-diagnostics"
    with ZipFile(direct/"ordinary-transfer/D9-ordinary-ten-wave.zip") as z:
        data=json.loads(gzip.decompress(z.read("d9-fixed-inputs.json.gz")))
    assert [r["row"] for r in rows]==data["primitive_labels"]
    return data,[r["coeff"] for r in rows]


def audit(p,src,obs):
    b=np.asarray(src["relative_columns_numerator"],dtype=np.int64)%p
    l=np.array([[int(q)%p for q in r] for r in obs],dtype=np.int64)
    t=np.array([[reduce_rational(q,p) for q in r] for r in src["primitive_upper_columns"]])
    weights=[int(x) for x in src["raw_integer_covector"]]
    keep=np.array([i for i,w in enumerate(weights) if w],dtype=np.int64)
    w=np.array([v%p for v in weights],dtype=np.int64)
    target=np.array(src["mixed_numerators"],dtype=np.int64)*pow(int(src["mixed_denominator"]),-1,p)%p
    assert np.all(l@b%p==0)
    _,piv=row_reduce(l,p)
    assert len(piv)==42
    inverse,_=row_reduce(np.concatenate((l[:,piv],np.eye(len(piv),dtype=np.int64)),axis=1),p)
    inverse=inverse[:,len(piv):]
    upper=np.zeros((len(b),11),dtype=np.int64)
    upper[piv,:]=inverse@t%p
    assert np.all(l@upper%p==t)
    nuisance=np.column_stack((b,upper))
    assert np.all(w@nuisance%p==0) and w@target%p!=0
    full=len(row_reduce(nuisance,p)[1])
    restricted=len(row_reduce(nuisance[keep],p)[1])
    base=len(row_reduce(b,p)[1])
    print(p,"relative rank",base,"full nuisance rank",full,"support",
          len(keep),"restricted rank",restricted,"source read",int(w@target%p))
    return base,full,len(keep),restricted


def minimal_pivots():
    loop=Path(__file__).resolve().parents[2]/"loop/two-loop-A/work/A0011-nine.json"
    data=json.loads(loop.read_bytes())
    rows=[[Fraction(q) for q in r[1:5]] for r in data["exact_matrix"]]
    names=data["rows"]
    basis=[names.index(k) for k in ("3330","3210 a","3210 d","3210 b")]
    for x in [*rows,[Fraction(3,11),Fraction(-2,7),Fraction(5),Fraction(17,4)]]:
        y0,yb=-x[0]/1512,x[1]/8064
        x3,x4=x[2]+47124*yb,x[3]+100485*yb
        ya=(4*x4-3*x3)/70560
        yd=(40*x4-23*x3)/2540160
        recovered=[sum(y*rows[j][i] for y,j in zip((y0,ya,yd,yb),basis))
                   for i in range(4)]
        assert recovered==list(x)
    from itertools import combinations
    families=sorted({n.split()[0] for n in names})
    pairs=[]
    def ordinary_rank(labels):
        matrix=[[reduce_rational(q,65537) for q in rows[j]] for j,n in enumerate(names)
                if n.split()[0] in labels]
        return len(row_reduce(matrix,65537)[1])
    assert all(ordinary_rank([f])<4 for f in families)
    for pair in combinations(families,2):
        if ordinary_rank(pair)==4:
            pairs.append(pair)
    assert pairs==[("3210","3321"),("3210","3330")]
    print("Four-pivot adjoint exact; two-family minimal bases:",pairs)


if __name__=="__main__":
    minimal_pivots()
    data,rows=primary()
    for prime in (1009,65537):
        assert audit(prime,data,rows)==(220,230,231,230)

