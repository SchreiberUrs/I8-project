"""Independent parent evaluations detecting the complete local Ward kernel."""
import json
import sys
import gzip
import io
from pathlib import Path
from marked_image import C,HERE,read,blob,mod,piv,P,Q,Z,M
import numpy as np

def chart():
    sep=C/"certificates/order3-centered-separation/order3-centered-separation.zip"
    d2=C/"certificates/order3-diagnostics/D2-audit.zip"
    indep=C/"order2/replays/order3-separation-independent.zip"
    loc=read(sep,"gram-affine-matrix-cert.json")
    K=Z(787,364)
    for j,(ix,(den,terms)) in enumerate(zip(loc["rem"],loc["rhs"])):
        K[ix,j]=den
        for i,v in terms:K[loc["cols"][i],j]=-v
    W=mod(np.load(io.BytesIO(blob(indep,"rank4-input/gram-affine-ward-6.npz")))["mat"].tolist())
    m=W.nrows(); n=W.ncols()
    N,rank=W.nullspace()
    assert rank==375
    N=M([[N[i,j] for j in range(rank)] for i in range(n)],P)
    with gzip.open(HERE/"marked-parent-graph-rows.json.gz","rt") as f:R=Z(json.load(f))
    ids=piv((mod(R.tolist())*N).transpose())
    assert len(ids)==375
    (HERE/"marked-chart.json").write_text(json.dumps(ids))
    print("chart independent rows",len(ids),"max",max(ids),flush=True)

if __name__=="__main__":chart()

