"""Determine the exact S2 action on the two labelled physical 3111 dual classes."""
from B6_mixed3111 import basis,np,Wdir,json
from B6_split_to_unit import convert
from flint import fmpz_mat,fmpq_mat
from hashlib import sha256
from pathlib import Path
def run():
    m,X,V=basis(False,[7]);a=(0,0,0)
    p=Wdir/'B6-3111-split.json';z=json.loads(p.read_bytes());allr=[]
    for swapped in (False,True):
        C=np.zeros((2,V.shape[1]),np.int64)
        for d,ji,coeff in z['terms']:
            d=tuple(d);ji=tuple(ji);s=1
            if swapped:s=(-1)**(d[1]*d[2]);d=(d[0],d[2],d[1],d[3]);ji=(ji[0],ji[2],ji[1],ji[3])
            _,idx=m.indices(d,a);i=idx[ji];C+=s*np.array(coeff)[:,None]*(X[d][i]@V)[None,:]
        allr.append(fmpq_mat(C.tolist()))
    u,v=allr;assert u.rank()==2
    change=v*u.transpose()*(u*u.transpose()).inv();assert change*u==v
    assert change*change==fmpq_mat([[1,0],[0,1]]) and change[0,0]+change[1,1]==0
    # convert() subsequently clears independent denominators and contents in
    # each functional. Recover their ratio by appending the sum as a control.
    ts=[[d,i,[*ab,sum(ab)]] for d,i,ab in z['terms']]
    ua,ub,uc=convert(z['grading'],ts)
    keys=list(set(ua)|set(ub)|set(uc));F=fmpq_mat([[a.get(k,0) for k in keys] for a in (ua,ub)])
    S=fmpq_mat([[uc.get(k,0) for k in keys]])*F.transpose()*(F*F.transpose()).inv()
    assert S*F==fmpq_mat([[uc.get(k,0) for k in keys]])
    assert S[0,0] and S[0,1]
    scale=fmpq_mat([[1/S[0,0],0],[0,1/S[0,1]]])
    T=scale*change*scale.inv()
    opts=[]
    for e in (1,-1):
        M=fmpq_mat([[int(i==j)+e*T[i,j] for j in range(2)] for i in range(2)])
        assert M.rank()==1
        r=next(i for i in (0,1) if any(M.tolist()[i]));v0=M.tolist()[r]
        assert fmpq_mat([v0])*T==e*fmpq_mat([v0])
        opts.append(dict(sign=e,row=list(map(str,v0))))
    doc=dict(split_exchange=[[str(x) for x in r] for r in change.tolist()],unit_exchange=[[str(x) for x in r] for r in T.tolist()],unit_eigenrows=opts,
        inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),p,Wdir/'B6_split_to_unit.py',Wdir/'B6_mixed3111.py')})
    out=Wdir/'B7-small-exchange.json';out.write_text(json.dumps(doc,indent=1)+'\n');print(doc,flush=True)
if __name__=='__main__':run()
