"""Transport the first released hook polynomial to the full fibre and evaluate the rational degree-ten row."""
from fractions import Fraction as Q
from pathlib import Path
import json
import numpy as np
import B11_later as L
import B11_hook_exact as X
import B11_released_hook as R
from B11_contacts import emap
from B11_physical_hook import make,shuffle
from B11_fibre import mod
def kinematic(rec):
    _,_,z=X.frame(89801,1009);Z=X.fmpz_mat(z.tolist());D=int(Z.det())
    dual=(X.fmpq_mat(Z).inv()*D).transpose()
    zz=np.zeros((14,14),dtype=object);zz[:7,::2]=z.astype(object)
    zz[7:,1::2]=[[int(dual[i,j]) for j in range(7)] for i in range(7)]
    l=zz[[0,1,13,12]];lab=zz[[2,3,4,9,10,11]]
    ms,_,A=X.labels()
    g1,g2,seq,edges=R.factors(*rec)
    cov=R.polynomials(l,lab,X.integral_exterior,ms,json.loads(R.EPS.read_bytes())['ends'],{g1,g2})
    ma=X.integral_exterior(l)[X.closed_masks(X.es)][emap]
    w=np.ones(5040,dtype=object)
    for e in edges:w*=ma[:,e]
    f=cov[g1[0]][g1[1]];g=cov[g2[0]][g2[1]][:,X.PERM(seq)]
    raw=X.fmpz_mat((f*w[None,:]).tolist())*X.fmpz_mat(g.tolist()).transpose()
    S=X.fmpq_mat(len(ms),len(ms))
    for j,m in enumerate(ms):S[j,j]=shuffle(m)
    A=A*S
    return A*X.fmpq_mat(raw+raw.transpose())*A.transpose()/D**16
def main():
    W=X.W;rec=json.loads(R.RELEASE.read_bytes())['recipes'][0]
    C=kinematic(rec);h=make(C,{})
    high=sum(c*h.value(m) for c,m in zip(R.ELL,R.M))
    rf=W/'B11-released-hook.json';assert str(high)==json.loads(rf.read_bytes())['exact_selected']['0']['functional']
    witness=W/'B11-later-exact.json';info=json.loads(witness.read_bytes())
    masks,coeff=info['witness_masks'],info['witness_coefficients']
    tt={};bs=[v for nu in L.PRIOR for v in L.getcols(4,nu,1)];dims={}
    for n in (8,12):
        k=(n-4)//4;ms=L.mask_groups((k+2,k+2,k,k))[L.WT]
        raw={m:x for m in ms if (x:=h.value(m))}
        projected,pr,num,no=L.project(n,raw)
        tt.update(projected);bs.extend(pr)
        dims[str(n)]=dict(raw_nonzero=len(raw),target=num,orthogonal_excluded=no)
    vals=L.delivery(tt);p=[L.delivery(v) for v in bs]
    keys=sorted(set(vals).union(*(v for v in p)))
    assert all(sum(c*x.get(m,0) for c,m in zip(coeff,masks))==0 for x in p)
    ranks=[X.qt([[y.get(m,0) for m in keys] for y in group]).rank() for group in (p,[*p,vals])]
    row=sum(c*vals.get(m,0) for c,m in zip(coeff,masks));assert row and ranks==[5,6]
    dst=W/'B11-published-degree-ten.json';deps=[Path(__file__),W/'B11_released_hook.py',W/'B11_physical_hook.py',W/'B11_later.py',R.RELEASE,rf,witness]
    dst.write_text(json.dumps(dict(frame=89801,published_recipe_index=0,recipe=rec,full_chiral_dimension=C.nrows(),high_functional=str(high),
        GL3_weight=L.WT,output_degree=10,rank_prior_then_with_hook=ranks,projections=dims,witness_masks=masks,witness_coefficients=coeff,
        witness_reads=[str(vals.get(m,0)) for m in masks],exact_later_row=str(row),residues={str(p):mod(row,p) for p in (1009,1013,65537)},
        inputs={s.name:X.digest(s) for s in deps}),indent=2)+'\n',encoding='utf-8')
    print([mod(row,p) for p in (1009,1013,65537)],X.digest(dst),flush=True)
if __name__=='__main__':main()

