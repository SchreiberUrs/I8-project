"""An exact quadratically ghost-valued dual test for soft k=(3,2,1,0)."""
import os
os.environ['I8_TATE_LEGS']='large,mid,small,zero'
os.environ['I8_TATE_PRIME']='1000003'
from B5_soft_tate_rational import *
import json
from math import gcd
from functools import reduce
def generate():
    G=output(2);null,nn=G.nullspace();assert nn==10
    A=make(1);M=make(2)
    labels=[];convert=[]
    for d in configs(2):
        for a in weightlist[2]:
            H=HZ(d,a);n=H.shape[1]
            if n==0:continue
            sc=orbitZ(d,a,H,2)[0] if a==T else 1
            Hmod=msolve(highest(d,a),(sc*H)%P)
            convert.append(Hmod)
            labels.extend((d,a,j,int(sc)) for j in range(n))
    mat=np.zeros((len(labels),len(labels)),np.int64);offset=0
    for v in convert:
        m=len(v);mat[offset:offset+m,offset:offset+m]=v;offset+=m
    rank=nmod_mat(A.tolist(),P).rank();best=None
    for j in range(nn):
        col=[int(null[i,j]) for i in range(null.nrows())]
        gi=reduce(gcd,col);x=[z//gi for z in col]
        if next(z for z in x if z)<0:x=[-z for z in x]
        z=mat@np.array([k%P for k in x],np.int64)%P
        assert not np.any((M@z)%P)
        aug=np.column_stack((A,z))
        if nmod_mat(aug.tolist(),P).rank()==rank:continue
        _,cs,rs=rr(aug,P);assert cs[-1]==aug.shape[1]-1
        det=int(nmod_mat(aug[np.ix_(rs,cs)].tolist(),P).det())
        score=(sum(bool(v) for v in x),max(map(abs,x)))
        if best is None or score<best[0]:best=(score,x,cs,rs,det)
    assert best
    _,x,cs,rs,det=best
    return dict(legs=K,prime=P,dimensions=[11,42,88],ranks=[9,32],nonboundary_augmented_minor=dict(rows=rs,cols=cs,det=det),
        convention='highest HZ columns, multiplied by scale and coefficient; harmonic evaluated at e7 squared; scalar multiplied by B(c,c)',
        terms=[dict(d=d,highest=a,column=j,scale=sc,coefficient=k) for (d,a,j,sc),k in zip(labels,x) if k])
if __name__=='__main__':
    got=generate();path=Path(__file__).with_name('B5-soft-3210-dual.json')
    if path.exists():assert json.loads(path.read_text())==json.loads(json.dumps(got))
    else:path.write_text(json.dumps(got,indent=2)+'\n')
    print('terms',len(got['terms']),got['nonboundary_augmented_minor'],flush=True)
