"""Rational degree-ten later row on a hook supplied in ordered determinant convention."""
from fractions import Fraction as Q
from pathlib import Path
import json
import B11_later as L
def run():
    W=L.W
    src=W/'B11-physical-hook.json'
    old=W/'B11-later-exact.json'
    rows=json.loads(src.read_bytes())['exact_components']
    witness=json.loads(old.read_bytes())
    masks=witness['witness_masks']
    coeff=witness['witness_coefficients']
    t={};before=[v for nu in L.PRIOR for v in L.getcols(4,nu,1)]
    record={}
    for n in (8,12):
        k=(n-4)//4
        a={int(m):Q(z) for m,z in rows[str((k+2,k+2,k,k))]['values'].items()}
        v,p,d,no=L.project(n,a)
        t.update(v);before.extend(p)
        record[str(n)]={'target_dimension':d,'orthogonal_excluded':no,'prior_vectors':len(p),'nonzero_after_projection':len(v)}
    out=L.delivery(t);bs=list(map(L.delivery,before))
    assert all(sum(c*b.get(m,0) for c,m in zip(coeff,masks))==0 for b in bs)
    allkeys=sorted(set(out).union(*(v.keys() for v in bs)))
    base=L.qt([[b.get(m,0) for m in allkeys] for b in bs])
    full=L.qt([[b.get(m,0) for m in allkeys] for b in [*bs,out]])
    assert base.rank()==5 and full.rank()==6
    val=sum(c*out.get(m,0) for c,m in zip(coeff,masks))
    assert val
    dst=W/'B11-later-physical.json'
    deps=[src,old,Path(__file__),W/'B11_later.py',W/'B11_physical_hook.py']
    dst.write_text(json.dumps(dict(seed=89801,column=0,GL3_weight=L.WT,degrees=record,output_degree=10,
        rational_ranks=[5,6],prior_rows=len(bs),witness_masks=masks,witness_coefficients=coeff,
        individual_output_values=[str(out.get(m,0)) for m in masks],exact_row_value=str(val),
        row_residues={str(p):L.mod(val,p) for p in (1009,1013,65537)},inputs={s.name:L.digest(s) for s in deps}),indent=2)+'\n',encoding='utf-8')
    print(val,L.digest(dst),flush=True)
if __name__=='__main__':run()

