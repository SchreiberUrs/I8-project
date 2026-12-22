"""An exact two-parameter regulator and horizontal-weight bounds for mixed auxiliary currents."""
from fractions import Fraction as Q
from itertools import combinations
from hashlib import sha256
import numpy as np,json,sys
from hard_centre import HERE
PINS={"clebsch-regular-detector.json":"da3cd93d9842a8134cb48a281bca176f28fa7501668e6f605aaae2ffcaa7776e"}
def choose():
    H=np.array([4,2,2,3],dtype=np.int64)
    for seed in range(5301,5500):
        rng=np.random.default_rng(seed);delta=rng.integers(-5,6,(8,4));delta[-1]=-delta[:-1].sum(axis=0)
        a=rng.integers(-6,7,(8,4,4));B=a-a.transpose(0,2,1)
        low=np.einsum("eij,ej->ei",B,delta);active=[];good=True
        for size in range(2,9):
            for I in combinations(range(8),size):
                y=list(I);D=delta[y].sum(axis=0);v=low[y].sum(axis=0)
                cf=int((H if size==8 else D)@v)
                if not cf:good=False;break
                active.append((I,cf))
            if not good:break
        if good:return seed,delta,B,active
    raise ValueError("no generic shear")
def test_charge(U,H,r,a):
    # Lift D* covectors into the fixed nondegenerate H9 by adding u(a) f4.
    i,j=next((i,j) for i,j in combinations(range(4),2) if H[i]*a[j]!=H[j]*a[i])
    de=H[i]*a[j]-H[j]*a[i];n=np.zeros(4,dtype=object);n[i]=a[j]/de;n[j]=-a[i]/de
    ub=-sum(U[k]*(H[k]+a[k]) for k in range(4))*n;uc=-U-ub
    assert ub@a==0 and uc@(a+H)==0 and not np.any(ub+uc+U)
    return ub,uc
def main():
    for name,pin in PINS.items():assert sha256((HERE/name).read_bytes()).hexdigest()==pin
    d=json.loads((HERE/'clebsch-regular-detector.json').read_text());r=np.array(d['charged_recoil']['covector'])
    a=np.array(list(map(Q,d['charged_recoil']['dual_test_vector'])),dtype=object)
    H=np.array(d['charged_recoil']['reference_total']);assert not int(r@H) and r@a==1
    seed,delta,B,active=choose();assert len(active)==247
    # Literal check at a sample spectrum using rational dot products of the momenta.
    g,j=d['support'][0]; frame=np.array(d['frames'][str(j)]); local=d['center_maps'][0]
    ell=np.array(list(map(Q,local['ell'])),dtype=object);q=np.array(local['delta'])
    raw=[frame[i]+frame[3+k] for i in range(3) for k in range(3)]
    mo=[p+q*(p@ell) for p in raw];tab=d['occupation_tables'][str(g)][0]
    h=np.array([p for p,n in zip(mo,sum(tab,[])) for _ in range(n)],dtype=object);assert np.array_equal(h.sum(axis=0),H)
    xx=next(x for x in range(1,260) if all((h[list(I)]+x*delta[list(I)]).sum(axis=0)@
             sum((B[t]@(h[t]+x*delta[t]) for t in I),np.zeros(4,dtype=object)) for I,_ in active))
    hh=h+xx*delta;ubase=np.array([b@v for b,v in zip(B,hh)],dtype=object)
    ub,uc=test_charge(ubase.sum(axis=0),H,r,a)
    def lift(u):return np.r_[u,u@a]
    poles=[]
    for i in range(8):poles.append((np.r_[hh[i],0],lift(ubase[i])))
    poles.extend([(np.array([0,0,0,0,1]),np.r_[r,0]+lift(ub)),
                  (-np.r_[H,1],-np.r_[r,0]+lift(uc))])
    assert not any(np.any(v) for v in (sum(x for x,y in poles),sum(y for x,y in poles)))
    assert all(x@y==0 and x[4]+y[4]-a@y[:4]==0 for x,y in poles)
    for I,_ in active:
        pp=sum((poles[t][0] for t in I)); vv=sum((poles[t][1] for t in I));assert pp@vv
    bounds=[dict(neutral_singletons=m,neutral_ghost_labels=g,required_recoils=10-m-g,max_mixed_poles=9-m-g)
            for g in (0,1) for m in range(9-g)]
    assert all(b['required_recoils']-b['max_mixed_poles']==1 for b in bounds)
    print("universal auxiliary hard split and lower shear seed",seed,"proper and full nontrivial pure-neutral subsets",len(active),"minimum leading mass slope",min(abs(2*v) for I,v in active),flush=True)
    print("sample hard split",xx,"all ten waves on the nondegenerate plane and on shell; all mixed forest weights leave at least one positive power",flush=True)
    if '--save' in sys.argv:
        (HERE/'charged-mixed-limit.json').write_text(json.dumps(dict(seed=seed,upper_delta=delta.tolist(),lower_skews=B.tolist(),bounds=bounds,sample_split=xx),indent=2)+'\n',encoding='ascii')
if __name__=='__main__':main()

