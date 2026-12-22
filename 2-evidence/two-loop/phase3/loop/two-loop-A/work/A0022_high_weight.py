"""Closed four-plane detector kernels for increasing perpendicular boost weights via Grassmannian spherical types."""
from itertools import combinations,product
from functools import cache
from time import perf_counter
import json
import physical_gravitino_cut
import numpy as np
from A0012_physical_spin11 import primitive,primes
from A0013_pole_dimensions import weights,sym
from A0020_spin_factors import char,dims,conjugate
from A0019_primitive_price import load
from A0013_angular_transfer import controls
def evalall(shapes,types,N,p):
    rt=np.array([pow(primitive(N,p),k,p) for k in range(N)],np.int64)
    grid=np.array(list(combinations(range(1,(N+1)//2),3)),np.int64).T
    x,y,z=grid;size=len(x)
    spin=weights(rt[np.array([a*x+b*y+c*z for a,b,c in product((-1,1),repeat=3)])%N],8,p)
    tensor=char(np.vstack((spin,np.full((1,size),p,dtype=np.int64))))
    H=sym(rt[np.array([x*0,2*x,-2*x,2*y,-2*y,2*z,-2*z])%N],13,p)
    def h(k):return H[k] if k>=0 else 0
    def so(a,b):
        if not b:return (h(a)-h(a-2))%p
        return ((h(a)-h(a-2))*(h(b)-h(b-4))-(h(a+1)-h(a-3))*(h(b-1)-h(b-3)))%p
    density=np.ones(size,np.int64)
    for i in range(3):
        for alpha in [2*grid[i]]+[2*(grid[i]+sg*grid[j]) for j in range(i) for sg in (1,-1)]:
            density=density*(1-rt[alpha%N])%p*(1-rt[-alpha%N])%p
    A=np.stack([tensor(mu)*density%p for mu in shapes]);B=np.stack([so(a,b) for a,b in types])
    assert size*(p-1)**2<2**62
    return A@B.T%p*pow(N**3,-1,p)%p
def main():
    st=perf_counter();controls();old=load('A0021-lowrank');rows=old['rows'];shapes=sorted({tuple(r[2]) for r in rows})
    types=[(a,b) for a in range(0,11,2) for b in range(0,a+1,2)]
    bound=max(dims(conjugate(mu),8) for mu in shapes);deg=max(sum(min(d,8-d) for d in mu) for mu in shapes)+10+2*max(a for a,b in types)
    N=53;assert N>deg
    d=1;R=np.zeros((len(shapes),len(types)),object);used=[]
    for p in primes(N):
        controls();r=evalall(shapes,types,N,p);R+=d*((r.astype(object)-R)*pow(d,-1,p)%p);d*=p;used.append(p)
        if d>2*bound:break
    assert all(0<=q<=bound for q in R.flat)
    p=next(primes(59));assert np.array_equal(R%p,evalall(shapes,types,59,p))
    co={mu:list(map(int,R[i])) for i,mu in enumerate(shapes)}
    oldS={tuple(mu):v for mu,v in old['Spin7_singlets']};assert all(co[mu][0]==oldS[mu] for mu in shapes)
    support=load('A0022-support');tab=load('A0022-rank-three-syzygies')['rows'];sgs=load('A0022-support')['even_label_kernel']
    src={(n,m,tuple(mu)):(D,pk,bl) for n,m,mu,D,pk,bl in sgs}
    limits={};small={}
    for w in (2,4,6,8,10):
        values={};t3=t4=1
        for n in range(4,10):
            b3=b4=0
            for nn,m,mu,L,I,S,oo,sg in rows:
                if nn!=n:continue
                mu=tuple(mu);lo=sum(v for (a,b),v in zip(types,co[mu]) if a<w)
                assert S<=lo<=I,(n,mu,w,lo,I)
                D,pk,bl=src[n,m,mu];b3+=min(oo,pk+(L-D)*lo) if D==0 or pk>=D*I else min(oo,bl+L*(lo-S))
                b4+=min(oo,L*lo)
            v=support['per_arity'][str(n)];b3=min(v['new_total'],b3+v['positive_jets']);b4=min(v['new_total'],b4+v['positive_jets'])
            values[n]=[b3,b4];t3+=b3;t4+=b4
        limits[w]=dict(above_rank_three_or_lower_weight=t3,above_rank_four_or_lower_weight=t4,by_arity=values)
    print(json.dumps(dict(spherical_types=types,spinor_shapes=[[mu,co[mu]] for mu in shapes],grid_degree=deg,grid=N,reconstruction_primes=used,
       extra_grid=[59,p],spherical_kernel_caps=limits,seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()

