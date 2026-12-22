"""An explicit modular minor detecting both 4x4 normalized hard trace matrices."""
from clebsch_killing_lift_rank import lookup,RHO,rank,P,np
from hard_centre import HERE
import json,sys
def run(save):
    lab,A,S=lookup(RHO[0],RHO[1],'common point')
    ix=[i for i,row in enumerate(lab) if row[-1]==0];_,p,_=rank(A[ix]);assert len(p)==32
    d=A[ix][:,p].copy();det=1
    for j in range(32):
        i=j+int(np.flatnonzero(d[j:,j])[0])
        if i!=j:d[[i,j]]=d[[j,i]];det=-det
        v=int(d[j,j]);det=det*v%P
        for i in range(j+1,32):d[i]=(d[i]-d[i,j]*pow(v,-1,P)%P*d[j])%P
    assert det
    for i in range(len(lab)):
        o,u,v,j=lab[i]
        if j:
            t=lab.index((o,u,v,0));assert not np.any((2*A[i]-A[t])%P)
    z=dict(prime=P,determinant=det,pivot_product_duals=p,labels=[lab[i] for i in ix],minor=A[ix][:,p].tolist(),projection_seed='phase() in clebsch_killing_lift_rank.py; masks and physical screen in clebsch_killing_volume.py')
    if save:(HERE/'killing-volume-minor.json').write_text(json.dumps(z,indent=2)+'\n',encoding='utf-8')
    print('normalized trace minor determinant',det,'modulo',P)
if __name__=='__main__':run('--save' in sys.argv)

