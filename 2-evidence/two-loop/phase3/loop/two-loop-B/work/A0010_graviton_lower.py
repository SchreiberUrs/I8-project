"""The deficient soft-graviton leg in the ordinary-tree row. Determine the
full six-wave MHV/anti-MHV coefficient on the chosen GX branch and for EACH
of the eight physical homogeneous sextic variations using the archived
rational determinant evaluator. Refit its two complete degree-4 invariants.
"""
from pathlib import Path
from contextlib import redirect_stdout
from io import StringIO
from fractions import Fraction as Q
import json,sys
from A0006_benchmark import controls
def main():
    controls();w=Path(__file__).resolve().parent
    chi=w.parents[2]/'work/two-loop/chi9-seven'
    arc=Path(__file__).resolve().parents[3]/'vendor/Codex/2026-11-08/continue-the-i8-deformation-proof-project/work'
    sys.path.insert(0,str(arc))
    with redirect_stdout(StringIO()):import seven_mhv_global as M
    data=json.loads((chi/'SEXTIC-HOMOGENEOUS-KERNEL.json').read_bytes())
    ks=[[Q(v) for v in r] for r in data['kernel']]
    get=M.V.V.inputs;sol,rest=get()
    assert len(sol)==139 and len(ks)==8 and all(len(k)==len(sol) for k in ks)
    vals=[];basis=[];seeds=[137,142,182,911]
    for n in seeds:
        controls();l,t=M.m.frame(6,n);basis.append(M.bases(t))
        orig=M.actual(l,t)
        row=[orig]
        try:
            for k in ks:
                M.V.V.inputs=lambda:([x+y for x,y in zip(sol,k)],rest)
                row.append(M.actual(l,t)-orig)
        finally:M.V.V.inputs=get
        vals.append(row)
    det=basis[0][0]*basis[1][1]-basis[0][1]*basis[1][0];assert det
    fits=[]
    for col in zip(*vals):
        a=(col[0]*basis[1][1]-col[1]*basis[0][1])/det
        b=(basis[0][0]*col[1]-basis[1][0]*col[0])/det
        assert all(a*x+b*y==v for (x,y),v in zip(basis,col))
        fits.append([str(a),str(b)])
    assert fits[0]==['0','0']
    return dict(frames=seeds,determining_minor=str(det),free_columns=data['free_columns'],
        fits=fits,rank=M.P.rref([[Q(x) for x in r] for r in fits[1:]])[1].__len__(),
        basis=['perfect matching','pair of triangles'],values=[[str(v) for v in r] for r in vals])
if __name__=='__main__':print(json.dumps(main(),indent=2))
