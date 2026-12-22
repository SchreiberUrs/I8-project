"""Test literal three-graph membership on the independent charged-root Ward chart."""
from marked_image import HERE,C,read,blob,P,mod,coljoin,piv,rankcert,Q,Z,M
from fractions import Fraction
from math import gcd
import numpy as np
import gzip
import json
def load_gz(p):
    with gzip.open(HERE/p,"rt") as f:return json.load(f)
def rect(m,rows,cols,typ=Z):
    return typ([[m[i,j] for j in cols] for i in rows])
def modular_q(a):
    n,d=a.numer_denom()
    return mod(n.tolist())*pow(int(d),-1,P)
def ascolumns(q):
    n=[]
    for j in range(q.ncols()):
        a,d=rect(q,range(q.nrows()),[j],Q).numer_denom()
        n.append([int(x) for x in a.entries()])
    return list(map(list,zip(*n)))
def main():
    ids=json.loads((HERE/"marked-chart.json").read_bytes())
    R=Z(load_gz("marked-parent-graph-rows.json.gz"))
    RT=rect(R,ids,range(787))
    z=Z([[int(i==31)-int(i==32)+int(i==33)] for i in range(787)])
    target=RT*z
    raw=load_gz("marked-parents.json.gz")
    H=[[x for w in raw["rows"][i] for x in w] for i in ids]
    extra=load_gz("marked-extra.json.gz")
    assert ids==extra["ids"]
    for row,r in zip(H,extra["rows"]):row.extend(x for w in r for x in w)
    a=mod(H);basis=piv(a);s0=len(basis)
    print("marked positive volumes",s0,"with literal 654",coljoin(a,mod(target.tolist())).rank(),flush=True)
    # Add cyclic lifts, then relative contacts only if not already sufficient.
    d2=C/"certificates/order3-diagnostics/D2-audit.zip"
    d4=C/"certificates/order3-diagnostics/D4-audit.zip"
    sep=C/"certificates/order3-centered-separation/order3-centered-separation.zip"
    loc=read(sep,"gram-affine-matrix-cert.json")
    K=Z(787,364)
    for j,(idx,(den,terms)) in enumerate(zip(loc["rem"],loc["rhs"])):
        K[idx,j]=den
        for i,c in terms:K[loc["cols"][i],j]=-c
    rawlocal=read(sep,"local-data.json.gz")
    F=Z(rawlocal["parent"]);FK=F*K;SK=RT*K
    offsets=Q(read(d2,"d2-section-columns.json")["local_scalar_lifts"])
    lifts=read(d2,"d2-unit-lifts.json.gz")
    trace=-Q(Z(read(d2,"d2-spin-rows.json.gz")["ordinary"])*Z([[int(x) for x in row] for row in lifts["nums"]]))/(8*int(lifts["den"]))
    unit=Q(RT)*offsets+Q(SK)*Q(FK).solve(trace-Q(F)*offsets,algorithm="dixon")
    unit_int=ascolumns(unit)
    unit_scales=[str(rect(unit,range(unit.nrows()),[j],Q).numer_denom()[1]) for j in range(11)]
    E=Z(read(d4,"d4-inputs/morning-local-separators.json.gz")["parent"])
    Y=Z(read(d4,"d4-inputs/morning-parent-matrix.json.gz")["n"])
    relmod=mod(SK.tolist())*mod(E.tolist()).inv()*mod(Y.tolist())
    mat=coljoin(a,mod(unit_int),relmod)
    pivs=piv(mat)
    selected_rel=[j-a.ncols()-11 for j in pivs if j>=a.ncols()+11]
    relcols=[];rel_scales=[]
    if selected_rel:
        rel=Q(SK)*Q(E).solve(Q(rect(Y,range(Y.nrows()),selected_rel)),algorithm="dixon")
        relcols=ascolumns(rel)
        rel_scales=[str(rect(rel,range(rel.nrows()),[j],Q).numer_denom()[1]) for j in range(rel.ncols())]
    I=Z([x+y+(relcols[i] if relcols else []) for i,(x,y) in enumerate(zip(H,unit_int))])
    sel=[j if j<a.ncols()+11 else a.ncols()+11+selected_rel.index(j-a.ncols()-11) for j in pivs]
    cols=rect(I,range(375),sel)
    Rm=mod(cols.tolist());rows=piv(Rm.transpose())
    assert len(rows)==len(pivs)
    square=rect(cols,rows,range(len(sel)))
    augmented=coljoin(Rm,mod(target.tolist())).rank()
    print("combined local rank at least",len(rows),"augmented rank mod prime",augmented,flush=True)
    cf=Q(square).solve(Q(rect(target,rows,[0])),algorithm="dixon")
    num,den=cf.numer_denom()
    dif=cols*num-int(den)*target
    residual=[(i,str(x)) for i,x in enumerate(dif.entries()) if x]
    win=not residual
    print("exact literal 654 witness",win,"residual support",len(residual),flush=True)
    result=dict(prime=P,positive_volume_rank=s0,combined_mod_rank=len(rows),augmented_mod_rank=augmented,
                selected_cols=pivs,rows=rows,minor=int(mod(square.tolist()).det()),
                selected_relative=selected_rel,exact_member=win,residual=residual,
                marked_trace_to_integer_column_scale=-8,unit_scales=unit_scales,relative_scales=rel_scales)
    if win:
        result["coefficients_integer_columns"]=list(map(str,cf.entries()))
    (HERE/"literal-654.json").write_text(json.dumps(result,indent=1))
if __name__=="__main__":main()
