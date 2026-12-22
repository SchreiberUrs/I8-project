"""Verify the charged-root marked trace image using integer parents and rational local graph coordinates."""
from pathlib import Path
import gzip
import io
import json
import sys
import zipfile
from fractions import Fraction
import numpy as np
from flint import fmpz_mat as Z, fmpq_mat as Q, nmod_mat as M

HERE=Path(__file__).resolve().parent
C=HERE.parent
P=1009
def blob(z,n):
    with zipfile.ZipFile(z) as a:return a.read(n)
def read(z,n):
    b=blob(z,n)
    return json.loads(gzip.decompress(b) if n.endswith(".gz") else b)
def mod(a):
    return M([[int(x)%P for x in row] for row in a],P)
def rational(a):
    n,d=Q(a).numer_denom()
    return mod(n.tolist())*pow(int(d)%P,-1,P)
def coljoin(*args):
    arrays=[a.tolist() for a in args]
    return M([sum((list(arr[i]) for arr in arrays),[]) for i in range(args[0].nrows())],P)
def piv(a):
    t,k=a.rref()
    out=[];i=0
    for j in range(k):
        while not t[j,i]:i+=1
        out.append(i);i+=1
    return out
def rankcert(a):
    cols=piv(a);rows=piv(a.transpose())
    det=int(M([[a[i,j] for j in cols] for i in rows],P).det()) if rows else 1
    assert det
    return dict(rank=len(cols),rows=rows,cols=cols,det=det)
def main():
    sep=C/"certificates/order3-centered-separation/order3-centered-separation.zip"
    d2=C/"certificates/order3-diagnostics/D2-audit.zip"
    d4=C/"certificates/order3-diagnostics/D4-audit.zip"
    indep=C/"order2/replays/order3-separation-independent.zip"
    raw=read(sep,"local-data.json.gz")
    Rpath=HERE/"marked-parent-graph-rows.json.gz"
    if not Rpath.exists():
        research=Path(sys.argv[1]);rows=list(raw["parent"])
        inds=json.loads((C/"audit-order3/upper-test/indices.json").read_bytes())
        for no in (10,11,12,13,14,15,0,1,2):
            rows+=np.load(research/"night-rank4"/f"one-upper-spectrum-{no}.npz")["a"].tolist()
            if len(rows)>max(inds):break
        with gzip.open(Rpath,"wt") as f:json.dump([rows[i] for i in inds],f,separators=(",",":"))
    with gzip.open(Rpath,"rt") as f:R=json.load(f)
    r=mod(R);det=int(r.det());assert det
    with gzip.open(HERE/"marked-parents.json.gz","rt") as f:tab=json.load(f)
    H=[[n for w in row for n in w] for row in tab["rows"]]
    X=r.inv()*mod(H)*pow(-8,-1,P)
    G=mod(raw["binary"])
    a=mod([list(map(int,read(d2,"d2-source-only-dual.json")["raw_integer_covector"]))])
    W=mod(np.load(io.BytesIO(blob(indep,"rank4-input/gram-affine-ward-6.npz")))["mat"].tolist())
    wt=W*X
    print("marked",X.rank(),"binary",(G*X).rank(),"W on marked",wt.rank(),flush=True)
    loc=read(sep,"gram-affine-matrix-cert.json")
    K=[[0]*364 for i in range(787)]
    for j,(ix,(den,terms)) in enumerate(zip(loc["rem"],loc["rhs"])):
        K[ix][j]=den
        for i,v in terms:K[loc["cols"][i]][j]=-v
    K=mod(K)
    E=mod(read(d4,"d4-inputs/morning-local-separators.json.gz")["parent"])
    Y=mod(read(d4,"d4-inputs/morning-parent-matrix.json.gz")["n"])
    rel=K*E.inv()*Y
    offsets=rational(read(d2,"d2-section-columns.json")["local_scalar_lifts"])
    lifts=read(d2,"d2-unit-lifts.json.gz")
    unit_tr=mod(read(d2,"d2-spin-rows.json.gz")["ordinary"])*mod(lifts["nums"])*pow(-8*int(lifts["den"]),-1,P)
    F=mod(raw["parent"])
    unit=offsets+K*(F*K).inv()*(unit_tr-F*offsets)
    both=coljoin(rel,unit,X)
    RR=rankcert(both);GG=rankcert(G*both)
    dr=a*G*X
    vals=list(map(int,dr.entries()))
    z=[[int(i==31)-int(i==32)+int(i==33)] for i in range(787)]
    src=rational([[s] for s in raw["particular"]])
    yz=coljoin(both,mod(z)).rank();ys=coljoin(G*both,G*src).rank()
    print("total dims",RR["rank"],GG["rank"],"ann W",(W*both).rank(),"with 654,source",yz,ys,
          "bare nonzero",sum(bool(x) for x in vals),flush=True)
    report=dict(prime=P,interpolation_det=det,marked_rank=X.rank(),marked_binary_rank=(G*X).rank(),
                marked_W_rank=wt.rank(),including_cyclic_local=RR,including_cyclic_binary=GG,
                tested_654_augmented_rank=yz,tested_source_augmented_rank=ys,bare_950_mod=vals)
    if any(vals):
        j=next(i for i,v in enumerate(vals) if v)
        x=Q(Z(R)).solve(Q([[row[j]] for row in H]),algorithm="dixon")
        n,d=x.numer_denom()
        assert Z(R)*n==Z([[row[j]*int(d)] for row in H])
        A=Z([list(map(int,read(d2,"d2-source-only-dual.json")["raw_integer_covector"]))])
        pair=Fraction(-int((A*Z(raw["binary"])*n)[0,0]),8*int(d))
        assert pair.numerator*pow(pair.denominator,-1,P)%P==vals[j]
        report["exact_witness"]=dict(word=tab["words"][j//9],root_role=j%9,column=j,
                                     graph_coords=[str(-Fraction(int(n[i,0]),8*int(d))) for i in range(787)],
                                     pairing=str(pair),value_mod=vals[j])
    (HERE/"marked-image.json").write_text(json.dumps(report,indent=1))
if __name__=="__main__":main()

