"""Exact simultaneous Clifford shear for physical two- and three-vertex cut trees."""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import numpy as np,json
from forward_clifford import T
root=Path(__file__).resolve().parent;om=T[1:].astype(object);I=np.eye(8,dtype=int).astype(object)
def omega(v):return sum(x*u for x,u in zip(v,om))
def example(dims,seed):
    rng=np.random.default_rng(seed);z=[];pos=0;n=sum(dims)
    t=rng.integers(1,4,n).astype(object);v=rng.integers(-3,4,(n,7)).astype(object);h=rng.integers(-4,5,n).astype(object)
    h[-1]-=Q(t@h+(v*v).sum(),t[-1])
    zeros=lambda k:np.zeros(k,dtype=object)
    S=zeros((8*n,8*n));Bder=[];Bcre=[];data=[]
    for d in dims:
        sl=slice(pos,pos+d);ts=t[sl];vs=v[sl];hs=h[sl];tau=int(ts@ts)
        bv=(ts@vs)*Q(1,tau);vp=vs-ts[:,None]*bv
        e=hs+2*(vs@bv)-ts*(bv@bv)+ts*Q((vp*vp).sum(),tau)
        sv=ts@hs+(vs*vs).sum();xs=e-ts*Q(sv,tau)
        assert ts@e==sv and not any(ts@vp) and ts@xs==0
        for i,j in product(range(d),repeat=2):
            u=(ts[i]*vp[j]+ts[j]*vp[i])*Q(1,tau)+(bv if i==j else 0)
            S[8*(pos+i):8*(pos+i+1),8*(pos+j):8*(pos+j+1)]=omega(u)
        Bder.extend(omega(w)+a*omega(bv) for a,w in zip(ts,vp))
        Bcre.extend((x+a*Q(sv,tau))*I for a,x in zip(ts,xs))
        data.append((tau,sv));pos+=d
    assert np.array_equal(S.T,-S) and sum(x[1] for x in data)==0
    Ad=np.hstack([w*I for w in t]);Ac=np.hstack([omega(w) for w in v])
    Bd=Ac.copy();Bc=np.hstack([w*I for w in h])
    assert not np.any(Ac-Ad@S)
    assert np.array_equal(Bd,np.hstack(Bder))
    assert np.array_equal(Bc-Bd@S,np.hstack(Bcre))
    assert not np.any(Ad@Bc.T+Ac@Bd.T)
    return dict(vertex_dimensions=dims,tau=[x[0] for x in data],mass_defects=list(map(str,[x[1] for x in data])),shear_dimension=len(S))
def main():
    rec=[example(ds,600+k) for k,ds in enumerate([(2,3),(1,4),(2,1,2),(1,2,2),(2,2,2),(2,3,1),(1,1,2,2)])]
    (root/'tree-cut-shear.json').write_text(json.dumps(rec,indent=1));print('exact full creation/derivative shears',len(rec),'vertex patterns')
if __name__=='__main__':main()
