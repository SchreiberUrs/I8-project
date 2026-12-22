"""Characteristic-zero symplectic-form pencil for the degree-four six-wave body."""
from fractions import Fraction as F
from itertools import combinations, permutations
from math import prod
from pathlib import Path
import random,json
import numpy as np
import five_final_frames as frames

root=Path(__file__).resolve().parent
edges=list(combinations(range(6),2))
skew=list(combinations(range(5),2))
J=frames.K.Ji.astype(object)
O0=np.zeros((5,5),dtype=object)
O0[:4,:4]=frames.K.J4

def rref(A):
    A=np.array([[F(int(x)) if isinstance(x,np.integer) else F(x) for x in r] for r in A],dtype=object)
    p=[];i=0
    for j in range(A.shape[1]):
        k=next((k for k in range(i,len(A)) if A[k,j]),None)
        if k is None:continue
        A[[i,k]]=A[[k,i]]
        A[i]=A[i]/A[i,j]
        for k in range(len(A)):
            if i!=k and A[k,j]:A[k]-=A[k,j]*A[i]
        p.append(j);i+=1
        if i==len(A):break
    return A,p

def kernel(A):
    M,p=rref(A);n=M.shape[1];out=[]
    for j in range(n):
        if j in p:continue
        v=np.zeros(n,dtype=object);v[j]=1;v[p]=-M[:len(p),j];out.append(v)
    return np.array(out,dtype=object)

def reverse(A):
    M,p=rref(np.column_stack((A,np.eye(len(A),dtype=int))))
    if p!=list(range(len(A))):raise ValueError('singular pivot')
    return M[:,len(A):]

def nullforms(Z):
    M=[[int(0)+Z[a,2*i]*Z[b,2*i+1]-Z[a,2*i+1]*Z[b,2*i] for a,b in skew] for i in range(6)]
    out=[]
    for row in kernel(M):
        A=0*O0
        for (i,j),x in zip(skew,row):A[i,j]=x;A[j,i]=-x
        out.append(A)
    return out

def radical(O):
    def pf(q):
        a,b,c,d=q
        return O[a,b]*O[c,d]-O[a,c]*O[b,d]+O[a,d]*O[b,c]
    v=np.array([(-1)**j*pf([a for a in range(5) if a!=j]) for j in range(5)],dtype=object)
    assert not any(O@v);return v

def coefficients(fn):
    f=fn(0);g=fn(1);h=fn(-1)
    return f,(g-h)*F(1,2),(g+h)*F(1,2)-f

def quad_ops(U,V):
    def mul(x,y):
        a,b=x;c,d=y
        return (a*c+b*d*U,a*d+b*c+b*d*V)
    def inv(x):
        a,b=x;n=a*(a+b*V)-b*b*U
        if not n:raise ValueError('nonunit in cut algebra')
        return ((a+b*V)/n,-b/n)
    def reduce(p):
        a,b,c=p
        return np.array([a+U*c,b+V*c],dtype=object)
    return mul,inv,reduce

def frame(seed,detector,t=1):
    U,_,_,*_=frames.frame(seed)
    L=U[0]+t*U[1]+t*t*U[2];ker=kernel(L@J)
    rng=random.Random(detector);u=sum((rng.randint(-4,4)*x for x in ker),0*ker[0])
    return np.vstack((L,u))

def reconstruct(Z,seed,origin=O0,order=2):
    rng=random.Random(seed)
    bases=nullforms(Z);assert len(bases)==5
    O1=sum((rng.randint(-5,5)*A for A in bases),0*O0)
    ell=coefficients(lambda t:radical(origin+t*O1))
    if len(rref(np.array(ell))[1])<3:raise ValueError('nongeneric radical curve')
    C0=Z.T@origin@Z;C1=Z.T@O1@Z
    assert not any(C0[2*i,2*i+1] or C1[2*i,2*i+1] for i in range(6))
    def mass(C,i,j):
        a,b=2*i,2*j
        return C[a,b+1]*C[a+1,b]-C[a,b]*C[a+1,b+1]
    masses={e:coefficients(lambda t:mass(C0+t*C1,*e)) for e in edges}
    val=0;infinity=0;receipts=[]
    for (i,j),poly in masses.items():
        c,b,a=map(F,poly)
        if not a*c*(b*b-4*a*c):raise ValueError('degenerate quadratic')
        U,V=-c/a,-b/a
        mul,inv,reduce=quad_ops(U,V)
        others=np.array([reduce(g) for e,g in masses.items() if e!=(i,j)],dtype=object)
        for s in others:inv(s)
        q=reduce(ell).T
        G=np.column_stack((Z[:,2*i:2*i+2],-Z[:,2*j:2*j+2]))
        _,ids=rref(G.T)
        if len(ids)!=4:raise ValueError('special combined leg planes')
        ab=reverse(G[ids])@q[ids]
        assert np.array_equal(G@ab,q)
        def companion(x,y):
            for h,k,sign in [(x,1,1),(y,0,-1)]:
                try:w=inv(h)
                except ValueError:continue
                return k,tuple(sign*v for v in w)
            raise ValueError('no common companion')
        u,du=companion(*ab[:2]);v,dv=companion(*ab[2:])
        K=mul(mul(du,dv),(C0[2*i+u,2*j+v],C1[2*i+u,2*j+v]))
        keep=[n for n in range(6) if n not in (i,j)]
        def sm(i,j):return reduce(masses[tuple(sorted((i,j)))])
        right=[sm(k,h) for k,h in combinations(keep,2)]+[sm(i,k)+sm(j,k) for k in keep]
        p3=sum((np.array(mul(mul(s,s),s),dtype=object) for s in right),np.array([0,0],dtype=object))
        pref=p3 if order==2 else (F(3),F(0))
        assert order in (1,2)
        R=tuple(F(16,3)*h for h in mul(mul(K,K),pref))
        val+=R[0]/c;infinity+=R[1]/a
        receipts.append((i,j,poly,R))
    assert not infinity,('spurious 1/z term',infinity)
    return val,receipts,O1

def attempt(Z,start,order=2):
    for k in range(start,start+100):
        try:return (k,*reconstruct(Z,k,order=order))
        except ValueError:pass
    raise ValueError('no regular pencil')

def main():
    rec=[]
    for seed in range(400,500):
        if frames.frame(seed) is None:continue
        Z=frame(seed,seed+17)
        assert not np.any(Z@J@Z.T)
        try:
            a,x,rs,_=attempt(Z,140);b,y,_,_=attempt(Z,711)
        except ValueError:continue
        assert x==y and x
        W=Z.copy();W[4]=3*W[4]+2*W[0]-5*W[3]
        h,z,_,_=attempt(W,811);assert z==81*x
        per=[4,5,0,2,1,3];T=Z[:,[2*i+j for i in per for j in (0,1)]]
        j,z,_,_=attempt(T,918);assert z==x
        rec.append(dict(frame=seed,detector=seed+17,pencils=[a,b,h,j],value_per_c=str(x)))
        print(rec[-1],flush=True)
        if len(rec)==3:break
    assert len(rec)==3
    (root/'five-quartic-pencil.json').write_text(json.dumps(dict(frames=rec,marked_residues=15,quadratic_conjugate_roots=30,no_inverse_linear_tail=True),indent=2))
if __name__=='__main__':main()
