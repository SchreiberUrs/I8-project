"""Truncated multivariate Taylor rings over the good prime 65537.
Integer array Cauchy products, exact bounded binary64 integer GEMMs, and
an object-scalar facade for tiny frame matrices. Only rank lower bounds
are inferred from this field. Denominator pivots must be units at origin.
"""
from itertools import product,combinations
from functools import cache
from fractions import Fraction
from math import prod
import numpy as np
P=65537
@cache
def layout(shape):
    coords=list(product(*(range(n+1) for n in shape)));lookup={k:i for i,k in enumerate(coords)};a=[];b=[];ptr=[]
    for k in coords:
        ptr.append(len(a))
        for e in product(*(range(x+1) for x in k)):
            a.append(lookup[e]);b.append(lookup[tuple(x-y for x,y in zip(k,e))])
    return coords,np.array(a),np.array(b),np.array(ptr)
def setring(shape):
    global shape_,coords,A,B,ptr,unit,N,dots
    shape_=tuple(shape);coords,A,B,ptr=layout(shape_);N=len(coords)
    unit=np.zeros(N,dtype=np.int64);unit[0]=1
    dots=[(A[l:r],B[l:r]) for l,r in zip(ptr,np.r_[ptr[1:],len(A)])]
def mul(x,y):
    # Shapes (jet,*tensor). Only the leading coefficient axis is convolved.
    if x.ndim!=y.ndim:
        if x.ndim<y.ndim:x=x.reshape((N,)+(1,)*(y.ndim-x.ndim)+x.shape[1:])
        else:y=y.reshape((N,)+(1,)*(x.ndim-y.ndim)+y.shape[1:])
    sh=np.broadcast_shapes(x.shape[1:],y.shape[1:]);size=prod(sh)
    if len(A)*size<3000000:return np.add.reduceat(x[A]*y[B],ptr,axis=0)%P
    out=np.empty((N,*sh),dtype=np.int64)
    for k,(a,b) in enumerate(dots):
        out[k]=np.sum(x[a]*y[b],axis=0)%P
    return out
def mm(x,y):
    n,m=x.shape[1:];u,o=y.shape[1:];assert m==u
    if m*max(map(lambda q:len(q[0]),dots))*(P-1)**2>=2**53:raise ArithmeticError('binary64 integer bound')
    out=np.empty((N,n,o),dtype=np.int64)
    a=x.astype(np.float64);b=y.astype(np.float64)
    for k,(i,j) in enumerate(dots):
        v=a[i].transpose(1,0,2).reshape(n,-1)@b[j].reshape(-1,o)
        out[k]=v.astype(np.int64)%P
    return out
def red(x):
    if isinstance(x,(int,np.integer)):return int(x)%P
    return int(x.numerator)%P*pow(int(x.denominator)%P,-1,P)%P
def const(x):return x if isinstance(x,Q) else Q(unit*red(x))
def var(i):
    if not shape_[i]:return const(0)
    ix=tuple(int(j==i) for j in range(len(shape_)));z=0*unit;z[coords.index(ix)]=1;return Q(z)
class Q:
    __slots__=('v',)
    def __init__(self,v):self.v=v
    def __eq__(self,x):return np.array_equal(self.v,const(x).v)
    def __bool__(self):return bool(np.any(self.v))
    def __add__(self,x):return Q((self.v+const(x).v)%P)
    __radd__=__add__
    def __neg__(self):return Q(-self.v%P)
    def __sub__(self,x):return Q((self.v-const(x).v)%P)
    def __rsub__(self,x):return Q((const(x).v-self.v)%P)
    def __mul__(self,x):
        if isinstance(x,Q):return Q(mul(self.v,x.v))
        return Q(self.v*red(x)%P)
    __rmul__=__mul__
    def inv(self):
        h=int(self.v[0]);assert h
        c=const(pow(h,-1,P));d=1
        while d<=sum(shape_):c=c*(2-self*c);d*=2
        return c
    def __truediv__(self,x):return self*const(x).inv()
    def __rtruediv__(self,x):return self.inv()*x
    def __pow__(self,n):
        if n<0:return self.inv()**(-n)
        if n==0:return const(1)
        if n==1:return self
        z=(self*self)**(n//2);return z*self if n%2 else z
def h(x):return int(const(x).v[0])
def pack(a):
    a=np.asarray(a,dtype=object)
    return np.stack([const(x).v for x in a.flat],axis=-1).reshape(N,*a.shape)
def reduce(a,n=None):
    z=np.array(a,dtype=object,copy=True);m,l=z.shape;p=[]
    for j in range(l if n is None else n):
        i=len(p)
        if i==m:break
        k=next((q for q in range(i,m) if h(z[q,j])),None)
        if k is None:continue
        if k!=i:z[[i,k]]=z[[k,i]]
        z[i]=z[i]*const(z[i,j]).inv()
        for q in range(m):
            if q!=i and z[q,j]:z[q]-=z[i]*z[q,j]
        p.append(j)
    return z,p
def det3(a):
    x,y,z=a.T
    return x[0]*(y[1]*z[2]-y[2]*z[1])+x[1]*(y[2]*z[0]-y[0]*z[2])+x[2]*(y[0]*z[1]-y[1]*z[0])
def solve3(a,v):
    for ix in combinations(range(4),3):
        m=a[list(ix)];d=det3(m)
        if not h(d):continue
        z=[]
        for j in range(3):
            n=m.copy();n[:,j]=v[list(ix)];z.append(const(det3(n))/d)
        assert np.array_equal(a@z,v)
        return z
    raise ValueError('degenerate compensation chart')
def dar(L,J):
    a,p=reduce(L);left=[i for i in range(12) if i not in p]
    b,ip=reduce((L@J)[:,left]);free=[i for i in range(8) if i not in ip]
    if len(p)!=4 or len(ip)!=4:raise ValueError('isotropic spin-frame pivot')
    rr=np.zeros((4,12),dtype=object);I=np.eye(4,dtype=int).astype(object)
    rr[:,[left[i] for i in free]]=I;rr[:,[left[i] for i in ip]]=-b[:,free].T
    r=list(rr);ps=[];qs=[]
    for _ in range(2):
        i,j=next((i,j) for i,j in combinations(range(len(r)),2) if h(r[i]@J@r[j]))
        u=r[i];v=r[j]*const(u@J@r[j]).inv();ps.append(u);qs.append(v)
        r=[w-v*(u@J@w)+u*(v@J@w) for q,w in enumerate(r) if q not in (i,j)]
    r=np.array(ps+qs,dtype=object);jr=np.block([[0*I[:2,:2],I[:2,:2]],[-I[:2,:2],0*I[:2,:2]]])
    assert np.array_equal(r@J@r.T,jr) and not np.any(r@J@L.T)
    return r,J@r.T@(-jr)
