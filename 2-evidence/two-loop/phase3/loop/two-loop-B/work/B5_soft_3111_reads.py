"""Two explicit dual H2 classes for the physical 3111 corner before Bose coupling."""
import os
os.environ['I8_TATE_LEGS']='large,small,small,small'
os.environ['I8_TATE_PRIME']='1000003'
from B5_soft_tate_rational import *
from pathlib import Path
import json
from functools import reduce
def build():
    N,dimker=output(2).nullspace();A=make(1);D=make(2);assert dimker==21
    labels=[];pieces=[]
    for d in configs(2):
        for a in weightlist[2]:
            H=HZ(d,a)
            if not len(H.T):continue
            s=orbitZ(d,a,H,2)[0] if a==T else 1
            pieces.append(msolve(highest(d,a),s*H%P))
            labels.extend((d,a,j,int(s)) for j in range(len(H.T)))
    cv=np.zeros((len(labels),len(labels)),np.int64);i=0
    for x in pieces:cv[i:i+len(x),i:i+len(x)]=x;i+=len(x)
    cand=[]
    for j in range(dimker):
        y=[int(N[i,j]) for i in range(N.nrows())];den=reduce(gcd,y)
        y=[z//den for z in y];cand.append(y)
    Z=A.copy();chosen=[];n0=len(rr(A,P)[1]);assert n0==19
    for y in sorted(cand,key=lambda u:(sum(bool(v) for v in u),max(map(abs,u)))):
        z=cv@np.array([v%P for v in y],np.int64)%P;assert not np.any(D@z%P)
        new=np.column_stack((Z,z));_,cs,rs=rr(new,P)
        if len(cs)==len(chosen)+n0:continue
        chosen.append([dict(d=d,highest=a,column=j,scale=s,coefficient=v) for (d,a,j,s),v in zip(labels,y) if v])
        Z=new
        if len(chosen)==2:break
    assert len(chosen)==2
    return dict(label=[3,1,1,1],dimensions=[22,93,195],ranks=[19,72],tests=chosen,
                augmented=dict(rows=rs,columns=cs,prime=P,det=int(nmod_mat(Z[np.ix_(rs,cs)].tolist(),P).det())))
if __name__=='__main__':
    obj=build();p=Path(__file__).with_name('B5-soft-3111-reads.json')
    if p.exists():assert json.loads(p.read_bytes())==json.loads(json.dumps(obj))
    else:p.write_text(json.dumps(obj,indent=2)+'\n')
    print('two dual cycle sizes',list(map(len,obj['tests'])),'augmented minor',obj['augmented']['det'],flush=True)

