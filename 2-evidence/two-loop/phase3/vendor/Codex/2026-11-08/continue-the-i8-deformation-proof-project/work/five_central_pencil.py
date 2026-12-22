"""Physical five-wave central body and six-wave top central harmonic by nested pencils."""
from fractions import Fraction as Q
from itertools import combinations
import random,json
import numpy as np
import five_quartic_pencil as P
from five_cut_field import Quadratic,Elem

def rr(A):
    x=np.array(A,dtype=object,copy=True)
    p=[];i=0
    for j in range(x.shape[1]):
        k=next((k for k in range(i,len(x)) if x[k,j]),None)
        if k is None:continue
        x[[i,k]]=x[[k,i]]
        x[i]=x[i]*(Q(1)/x[i,j])
        for k in range(len(x)):
            if k!=i and x[k,j]:x[k]-=x[i]*x[k,j]
        p.append(j);i+=1
        if i==len(x):break
    return x,p
def ker(A):
    M,p=rr(A);n=M.shape[1];out=[]
    for j in range(n):
        if j in p:continue
        v=np.zeros(n,dtype=object);v[j]=Q(1);v[p]=-M[:len(p),j];out.append(v)
    return out
def inv(A):
    M,p=rr(np.column_stack((A,np.eye(len(A),dtype=object))))
    if p!=list(range(len(A))):raise ValueError('singular minor')
    return M[:,len(A):]
def forms(Z):
    bs=[]
    for row in ker([[Z[a,2*i]*Z[b,2*i+1]-Z[b,2*i]*Z[a,2*i+1] for a,b in P.skew] for i in range(Z.shape[1]//2)]):
        B=np.zeros((5,5),dtype=object)
        for (a,b),z in zip(P.skew,row):B[a,b]=z;B[b,a]=-z
        bs.append(B)
    return bs
def apply(R,ls):
    if isinstance(ls[0],np.ndarray):
        return np.array([apply(R,cs) for cs in zip(*ls)],dtype=object)
    return R(ls[0]+R.u*ls[2],ls[1]+R.v*ls[2])
def mass(C,e):
    i,j=e;a,b=2*i,2*j;return C[a,b+1]*C[a+1,b]-C[a,b]*C[a+1,b+1]
def setup(Z,O,seed):
    rng=random.Random(seed);bs=forms(Z);n=Z.shape[1]//2
    assert len(bs)==11-n
    O1=sum((A*rng.randint(-6,6) for A in bs),0*O)
    ell=P.coefficients(lambda t:P.radical(O+O1*t))
    if len(rr(ell)[1])!=3:raise ValueError('pencil through rank-two point')
    C0=Z.T@O@Z;C1=Z.T@O1@Z
    assert not any(C0[2*i,2*i+1] or C1[2*i,2*i+1] for i in range(n))
    masses={e:P.coefficients(lambda z:mass(C0+C1*z,e)) for e in combinations(range(n),2)}
    return O1,ell,C0,C1,masses
def cutring(poly):
    c,b,a=poly
    if not a or not c or not b*b-4*a*c:raise ValueError('nonregular mass')
    return Quadratic(-c/a,-b/a)
def fused(Z,i,j,R,ell,C0,C1):
    G=np.column_stack((Z[:,2*i:2*i+2],-Z[:,2*j:2*j+2]));_,ix=rr(G.T)
    if len(ix)!=4:raise ValueError('small combined leg span')
    q=apply(R,ell);ab=inv(G[ix])@q[ix]
    assert all(not v for v in G@ab-q)
    def companion(a):
        for i in (0,1):
            try:
                d=Q(1)/a[i]
                return np.array([0,d] if i==0 else [-d,0],dtype=object)
            except (ZeroDivisionError,ValueError):pass
        raise ValueError('singular companion')
    x,y=companion(ab[:2]),companion(ab[2:])
    C=np.array([[R(C0[a,b],C1[a,b]) for b in (2*j,2*j+1)] for a in (2*i,2*i+1)],dtype=object)
    return q,ab,x,y,x@C@y
def s(masses,i,j):return masses[tuple(sorted((i,j)))]
def regular_call(fn,seed,attempts=50):
    for h in range(seed,seed+attempts):
        try:return fn(h)
        except (ZeroDivisionError,ValueError):pass
    raise ValueError('no regular pencil')
def five(Z,O,seed,order=2):
    # The ratio f5/recursive(f4) is exactly two at each order in our units.
    O1,ell,C0,C1,masses=setup(Z,O,seed)
    ans=0;tail=0
    for (i,j),poly in masses.items():
        R=cutring(poly)
        _,_,_,_,K=fused(Z,i,j,R,ell,C0,C1)
        rest=list(k for k in range(5) if k not in (i,j));pi=Q(1)
        for edge in combinations(rest,2):pi=pi*apply(R,masses[edge])
        r=-2*(K**2)*(pi**(order-1))
        ans+=r.a/poly[0];tail+=r.b/poly[2]
    assert not tail
    return ans
def project_pair(Z,V,O,O1,i,j,R,ell,C0,C1):
    q,ab,x,y,K=fused(Z,i,j,R,ell,C0,C1)
    d=V[2*i:2*i+2]@ab[:2]-V[2*j:2*j+2]@ab[2:]
    k=next(a for a in range(5) if q[a]);idx=[a for a in range(5) if a!=k]
    G=np.vstack([Z[a]-Z[k]*(q[a]/q[k]) for a in idx]+[V-Z[k]*(d/q[k])])
    zz=np.column_stack((G[:,2*i:2*i+2]@ab[:2],G[:,2*i:2*i+2]@x+G[:,2*j:2*j+2]@y,*(G[:,2*a:2*a+2] for a in range(6) if a not in (i,j))))
    assert all(not v for v in G[:,2*i:2*i+2]@ab[:2]-G[:,2*j:2*j+2]@ab[2:])
    Ochild=np.zeros((5,5),dtype=object)
    for a in range(4):
        for b in range(4):
            Ochild[a,b]=R(O[idx[a],idx[b]],O1[idx[a],idx[b]])
    pf=(-1)**k*q[k]
    assert P.radical(Ochild)[4]==pf
    return zz,Ochild,pf,K
def det(A):
    d=Q(1);A=np.array([[z if isinstance(z,Elem) else Q(z) for z in row] for row in A],dtype=object)
    for j in range(len(A)):
        k=next((k for k in range(j,len(A)) if A[k,j]),None)
        if k is None:return 0
        if k!=j:A[[k,j]]=A[[j,k]];d=-d
        z=A[j,j];d*=z
        for k in range(j+1,len(A)):
            if A[k,j]:A[k,j:]-=A[j,j:]*(A[k,j]/z)
    return d
def central(Z6,seed,childseed=581,order=2):
    Z=Z6[:5];O=P.O0;O1,ell,C0,C1,masses=setup(Z,O,seed)
    out=0;tail=0;trs=0;alt=0
    for (i,j),poly in masses.items():
        R=cutring(poly);zz,oc,pf,K=project_pair(Z,Z6[5],O,O1,i,j,R,ell,C0,C1)
        f=regular_call(lambda z:five(zz,oc,z,order),childseed)
        r=-(K**2)*(pf**4)*f
        out+=r.a/poly[0];tail+=r.b/poly[2]
    for j,k in combinations(range(1,6),2):
        a=(0,j,k);b=tuple(i for i in range(6) if i not in a)
        poly=tuple(map(sum,zip(*(masses[e] for e in combinations(a,2)))))
        R=cutring(poly)
        def pi(a):
            w=R(1)
            for e in combinations(a,2):w=w*apply(R,masses[e])
            return w
        X,Y=pi(a),pi(b)
        t=det(Z6[:,[2*i+b for i in a for b in (0,1)]])
        assert order in (1,2)
        r=-2*t**4*((X/Y+Y/X) if order==2 else (1/Y+1/X))
        out+=r.a/poly[0];tail+=r.b/poly[2];trs+=r.a/poly[0]
        alt+=-2*t**4/poly[0]
    return out,alt,tail,trs
