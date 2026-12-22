"""Exact simultaneous five-pole interpolation on a rank-one soft spin-frame slice."""
from A0011_pair_dual import T,N,S,J,O,Q,ED,ek,pair,controls,W
from fractions import Fraction
from itertools import combinations,permutations
from math import prod
from random import Random
from pathlib import Path
from hashlib import sha256
from flint import fmpq_poly as Poly,fmpq,fmpq_mat
import numpy as np,json
def fq(x):return fmpq(str(x))
def polynomial(x):return x if isinstance(x,Poly) else Poly([fq(x)])
def det4(A):
    # Division free also at a rank deficient origin.
    def m(a,b,i,j):return A[a,i]*A[b,j]-A[a,j]*A[b,i]
    total=0
    for i,j in combinations(range(4),2):
        k,l=[k for k in range(4) if k not in (i,j)]
        total+=(-1)**(i+j-1)*m(0,1,i,j)*m(2,3,k,l)
    return total
def cofactor(L,a,b):
    Z=L[:,[2*a,2*a+1,2*b,2*b+1]]
    out=np.empty(5,dtype=object)
    for k in range(5):out[k]=(-1)**k*det4(np.delete(Z,k,axis=0))
    return out
def boundary(L,rows,cut):
    i,j=cut;rem=[k for k in range(6) if k not in cut]
    m={e:det4(L[:,[2*e[0],2*e[0]+1,2*e[1],2*e[1]+1]]) for e in ED}
    assert not m[cut]
    def s(a,b):
        if a==b:return 0
        if a==-1:return s(i,b)+s(j,b)
        if b==-1:return s(a,i)+s(a,j)
        return m[ek(a,b)]
    J2=np.array([[0,1],[-1,0]],dtype=object);om=np.zeros((5,5),dtype=object);om[:4,:4]=np.kron(np.eye(2,dtype=int),J2)
    def X(h,k,a,b):
        u=np.vstack((L,rows[h]));v=np.vstack((L,rows[k]))
        p=u[:,2*i:2*i+2];q=v[:,2*j:2*j+2]
        uu=cofactor(u,j,a)@p;vv=cofactor(v,i,b)@q
        return uu@J2@p.T@om@q@J2@vv
    a,b,c,d=rem
    drop={cut,ek(j,a),ek(i,b),ek(j,c),ek(i,d)}
    x=X(0,1,a,b)*X(2,3,c,d)*prod(v for e,v in m.items() if e not in drop)
    child=[-1]+rem;G=np.empty((4,4),dtype=object)
    for h,k in np.ndindex(G.shape):G[h,k]=s(rem[h],rem[k])
    gs=det4(G)*sum(s(a,b)**2 for a,b in combinations(child,2))
    mm=0
    for a,b in combinations(child,2):
        c,d,e=[k for k in child if k not in (a,b)]
        mm+=s(a,b)**3*s(c,d)*s(d,e)*s(e,c)
    return [x*(-2)*gs,x*fmpq(-2,3)*mm],prod(v for e,v in m.items() if e!=cut)
def pencil(seed):
    hard=T.four(*T.m.frame(5,seed));s=np.array([Q(x) for x in (2,-1,3,4)],dtype=object);ji=T.little(6)
    ref=[hard[:,:2],hard[:,2:4]];z=[s@O@q for q in ref]
    vec=[a[:,1]*b[0]-a[:,0]*b[1] for a,b in zip(ref,z)]
    p=np.column_stack((s,0*s,hard));u=np.zeros_like(p);v=np.zeros_like(p)
    for h,(a,w,co) in enumerate(zip((u,v),vec,z)):
        a[:,1]=w;a[:,2+2*h:4+2*h]=-np.outer(s,co)
    assert all(not np.any(a@ji@a.T) for a in (p,p+u,p+v,p+2*u-3*v))
    assert all(not q[:,0]@O@q[:,1] for q in np.hsplit(p+2*u-3*v,6))
    rng=Random(seed);pv=next(q for q in combinations(range(6,12),4) if N.det((p@ji)[:,q]));ki=N.inv((p@ji)[:,pv])
    ds=[]
    for _ in range(4):
        d=np.array([Q(rng.randint(1,4)) for k in range(12)],dtype=object);d[list(pv)]=0
        du=np.zeros_like(d);dv=np.zeros_like(d)
        for src,arr in [(u,du),(v,dv),(p,d)]:
            arr[list(pv)]=-ki@(src@ji@d)
        assert not np.any((p+2*u-3*v)@ji@(d+2*du-3*dv))
        ds.append((d,du,dv))
    return p,u,v,ds
def line(A,B):
    out=np.empty(A.shape,dtype=object)
    for idx in np.ndindex(A.shape):out[idx]=Poly([fq(A[idx]),fq(B[idx])])
    return out
def five(seed):
    base,dx,dy,ds=pencil(seed);coords=[];vals=[];degs=[]
    for i in range(1,6):
        ix=[0,1,2*i,2*i+1]
        a=det4((base+dx)[:,ix]);b=det4((base+dy)[:,ix])
        r=(Q(1),-a/b) if b else (Q(0),Q(1));assert a*r[0]+b*r[1]==0 and (a or b)
        x,y=r;coords.append(r)
        P=line(base,x*dx+y*dy);rows=[line(d,x*du+y*dv) for d,du,dv in ds]
        raw,den=boundary(P,rows,(0,i));degs.append([q.degree() for q in raw])
        # All four other soft-pair masses vanish linearly at this origin.
        assert all(not den[k] for k in range(4)) and den[4]
        def ev(A):return np.array([Q(str(z(1))) for z in A.flat],dtype=object).reshape(A.shape)
        PP=ev(P);rr=[ev(v) for v in rows];order=[0,i,*[j for j in range(1,6) if j!=i]]
        ix=[2*k+h for k in order for h in range(2)]
        target=pair(PP[:,ix],[[v[ix]] for v in rr])
        assert [Q(str(a(1)/den(1))) for a in raw]==target
        vals.append(raw)
    assert len(set(coords))==5
    cert=[]
    for k in range(5):
        H=fmpq_mat([[str(x**(k-j)*y**j) for j in range(k+1)] for x,y in coords])
        Y=fmpq_mat([[v[k] for v in row] for row in vals])
        R=fmpq_mat([a+b for a,b in zip(H.tolist(),Y.tolist())])
        assert R.rank()==H.rank(),(seed,k,H.rank(),R.rank())
        A=(H.transpose()*H).inv()*H.transpose()*Y
        assert H*A==Y
        cert.append(dict(degree=k,rank=H.rank(),target_rank=Y.rank(),cartesian_coefficients=[[str(z) for z in r] for r in A.tolist()]))
    return dict(seed=seed,lines=[[str(x),str(y)] for x,y in coords],degrees=degs,compatible=cert)
def main():
    controls();return dict(fivefold_soft_boundary=[five(k) for k in (132,137)],interpretation='First five homogeneous coefficients on five physical lines; orders >=4 separate all five rays.',
        sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),W/'A0011_pair_dual.py',W/'A0011_quintic_cut.py')})
if __name__=='__main__':print(json.dumps(main(),indent=1))

