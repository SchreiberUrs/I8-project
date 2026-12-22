"""Broken Spin7 rotation on the complete SU4-singlet five-plane residual Ward fibre."""
from itertools import combinations,product
from functools import cache
import numpy as np,json,sys
import five_angular_frames as F
import geometric_trace_map as M
root=M.root
pairs=list(combinations(range(4),2))
def pl(x):
    a,b=x
    return np.array([a[i]*b[j]-a[j]*b[i] for i,j in pairs])
def samples(rng,b,n,p):
    if b in (0,4):return np.array([[1]],dtype=np.int64)
    out=[]
    for _ in range(n):
        v=rng.integers(-7,8,(2,4)) if b==2 else rng.integers(-7,8,4)
        out.append(pl(v) if b==2 else v)
    return np.array(out)%p
def point_basis(b,dim,p):
    rng=np.random.default_rng(5126+b)
    while True:
        v=samples(rng,b,dim+12,p);w=samples(rng,b,dim+12,p)
        P=(w@v.T%p)**2%p;P=P**2%p
        _,cols,rows=M.rr(P,p)
        if len(cols)==dim:return v[cols],w[rows],F.inverse(P[rows][:,cols],p)
def fock(b,pts,p):
    if b==0:return [0],np.ones((1,1),dtype=np.int32)
    if b==4:return [65535],np.ones((1,1),dtype=np.int32)
    if b==1:ms=[1<<i for i in range(4)];coords=pts.T
    elif b==2:ms=[(1<<i)|(1<<j) for i,j in pairs];coords=pts.T
    else:ms=[15^(1<<i) for i in range(4)];coords=pts.T*np.array([1,-1,1,-1])[:,None]
    inds=[];vals=[]
    for t in product(range(len(ms)),repeat=4):
        inds.append(sum(ms[j]<<(4*i) for i,j in enumerate(t)))
        vals.append(coords[t[0]]*coords[t[1]]%p*coords[t[2]]%p*coords[t[3]]%p)
    return inds,np.array(vals,dtype=np.int32)
@cache
def pairmaps():
    ls=[];bitsets=np.arange(65536)
    # Complex Spin6 four-flavour symplectic form for a chosen unit vector.
    for r in (0,1):
        for i,j,c in [(0,1,1),(1,0,-1),(2,3,1),(3,2,-1)]:
            a,b=4*i+r,4*j+r+2;ab=(1<<a)|(1<<b)
            k=bitsets[(bitsets&ab)==0];z=k|ab
            lo,hi=sorted((a,b));inter=(1<<hi)-(1<<(lo+1))
            s=np.array([(-1)**((int(h&inter).bit_count())+(a>b))*c for h in k],dtype=np.int32)
            ls.append((k,z,s[:,None]))
    return ls
def broken(a,p):
    z=np.zeros_like(a)
    for src,dst,s in pairmaps():
        z[dst]+=s*a[src];z[src]+=s*a[dst]
    return z%p
def build(p):
    A=np.zeros((65536,177),dtype=np.int32);I=np.zeros((177,177),dtype=np.int64);pos=0;res={}
    for b,n in enumerate([1,35,105,35,1]):
        v,w,inv=point_basis(b,n,p);r,f=fock(b,v,p);A[r,pos:pos+n]=f;I[pos:pos+n,pos:pos+n]=inv;pos+=n
        res[f'q{b}']=w
    z=broken(A,p);rng=np.random.default_rng(887)
    for j in range(4):
        if j:z=((broken(broken(z,p),p)-4*j*j*z)%p).astype(np.int32)
        inds=np.flatnonzero(np.any(z,axis=1));rng.shuffle(inds)
        # Select rows in batches, then check that all remaining blocks introduce no rank.
        pi=[];base=np.zeros((0,177),dtype=np.int64);chosen=[]
        for chunk in np.array_split(inds,max(1,len(inds)//500)):
            v=z[chunk].astype(np.int64)
            if pi:v=(v-v[:,pi]@base)%p
            _,cc,rr=M.rr(v,p)
            if rr:
                chosen.extend(chunk[rr].tolist());base,pi,_=M.rr(z[chosen].astype(np.int64),p)
        mat=z[chosen].astype(np.int64);res[f'r{j}']=np.array(chosen)
        res[f'D{j}']=mat@I%p
        print('fibre order',j,'rank',len(pi),flush=True)
    # On the full fibre the n=2 mod 4 sectors add 14 to the 30 at n=0 mod 4.
    if len(res['D0'])!=133:raise ValueError('full geometric Spin7 invariant fibre must have dimension 44')
    np.savez(root/f'five-angular-fibre-{p}.npz',**res)
if __name__=='__main__':build(int(sys.argv[1]))
