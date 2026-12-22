"""Small exact rectangular Taylor algebra. Variable t has degree one;
variable s has degree zero (hard emitter) or three (high emitter).
Array contractions use cleared integers with the same degree ledger."""
import numpy as np
from fractions import Fraction
from math import lcm
from physical_gravitino_cut import fmpz_mat
from flint import fmpq
from itertools import combinations,product
from functools import cache
D=3
@cache
def coords(d):
    shape=(1,d) if isinstance(d,int) else d
    return tuple(product(*(range(n+1) for n in shape)))
@cache
def pairs(d):
    cc=coords(d);idx={p:i for i,p in enumerate(cc)}
    return tuple(tuple((idx[j],idx[tuple(x-y for x,y in zip(k,j))]) for j in product(*(range(n+1) for n in k))) for k in cc)
def const(x):
    if isinstance(x,Q):return x
    v=fmpq(int(x.numerator),int(x.denominator)) if isinstance(x,Fraction) else fmpq(x)
    return Q((v,)+(0,)*(len(coords(D))-1))
def variable(*ix):
    z=[0]*len(coords(D));z[coords(D).index(ix)]=fmpq(1);return Q(tuple(z))
class Q:
    __slots__=('v',)
    def __init__(self,v):self.v=v
    def __bool__(self):return any(self.v)
    def __eq__(self,b):return self.v==const(b).v
    def __neg__(self):return Q(tuple(-x for x in self.v))
    def __add__(self,b):return Q(tuple(x+y for x,y in zip(self.v,const(b).v)))
    __radd__=__add__
    def __sub__(self,b):return self+-const(b)
    def __rsub__(self,b):return const(b)+-self
    def __mul__(self,b):
        if not isinstance(b,Q):return Q(tuple(v*const(b).v[0] for v in self.v))
        return Q(tuple(sum(x*y for i,j in ij if (x:=self.v[i]) and (y:=b.v[j])) for ij in pairs(D)))
    __rmul__=__mul__
    def inv(self):
        d=fmpq(self.v[0]);assert d
        u=[1/fmpq(d)]
        for ij in pairs(D)[1:]:u.append(-sum(self.v[i]*u[j] for i,j in ij if i)/d)
        return Q(tuple(u))
    def __truediv__(self,b):return self*const(b).inv()
    def __rtruediv__(self,b):return self.inv()*b
    def __pow__(self,n):
        if n<0:return self.inv()**(-n)
        if n==0:return const(1)
        if n==1:return self
        z=(self*self)**(n//2);return z*self if n%2 else z
def h(x):return const(x).v[0]
def det(a):
    # Use a division-free row expansion if the constant matrix is singular.
    a=np.array(a,dtype=object,copy=True);n=len(a)
    if n==1:return a[0,0]
    fac=const(1)
    for i in range(n):
        k=next((j for j in range(i,n) if h(a[j,i])),None)
        if k is None:
            if i==n-1:return fac*a[i,i]
            return fac*sum((-1)**(j-i)*a[j,i]*det(a[[k for k in range(i,n) if k!=j],i+1:]) for j in range(i,n) if a[j,i])
        if k!=i:a[[i,k]]=a[[k,i]];fac=-fac
        d=const(a[i,i]);fac*=d;iv=d.inv()
        for j in range(i+1,n):
            if a[j,i]:a[j,i+1:]-=a[i,i+1:]*(iv*a[j,i])
    return fac
def reduce(A,needed=None):
    a=np.array(A,dtype=object,copy=True);m,n=a.shape;p=[]
    for j in range(n if needed is None else needed):
        i=len(p)
        if i==m:break
        k=next((q for q in range(i,m) if h(a[q,j])),None)
        if k is None:continue
        if k!=i:a[[i,k]]=a[[k,i]]
        a[i]=a[i]*const(a[i,j]).inv()
        for q in range(m):
            if q!=i and a[q,j]:a[q]-=a[i]*a[q,j]
        p.append(j)
    return a,p
def coordinate(L,J):
    a,p=reduce(L);left=[i for i in range(12) if i not in p]
    b,ip=reduce((L@J)[:,left]);free=[i for i in range(8) if i not in ip]
    assert len(p)==len(ip)==len(free)==4
    rr=np.zeros((4,12),dtype=object);I=np.eye(4,dtype=int).astype(object)
    rr[:,[left[i] for i in free]]=I;rr[:,[left[i] for i in ip]]=-b[:,free].T
    K=np.zeros((12,4),dtype=object);K[[left[i] for i in free]]=I;K[p]=-a[:,[left[i] for i in free]]
    assert not np.any(L@K) and not np.any(rr@J@L.T) and np.array_equal(rr@K,I)
    return rr,K
class A:
    def __init__(self,vs):self.v=tuple(vs)
    def map(self,f):return A(f(x) for x in self.v)
    def __getitem__(self,k):return self.map(lambda x:x[k])
    def __add__(self,b):return A(x+y for x,y in zip(self.v,b.v))
    def __sub__(self,b):return A(x-y for x,y in zip(self.v,b.v))
    def transport(self,b,f):
        if not isinstance(b,A):return self.map(lambda x:f(x,b))
        return A(sum(f(self.v[i],b.v[j]) for i,j in ij) for ij in pairs(D))
    def __matmul__(self,b):return self.transport(b,lambda x,y:x@y)
    def __mul__(self,b):return self.transport(b,lambda x,y:x*y)
    def reshape(self,*sh):return self.map(lambda v:v.reshape(*sh))
    @property
    def T(self):return self.map(lambda v:v.T)
    def swapaxes(self,*s):return self.map(lambda v:v.swapaxes(*s))
    def sum(self):return Q(tuple(np.sum(v) for v in self.v))
def array(X):
    flat=[const(x).v for x in X.flat];d=lcm(*(int(fmpq(x).q) for z in flat for x in z))
    return A(np.array([int(d*v[i]) for v in flat],dtype=object).reshape(X.shape) for i in range(len(coords(D)))),d
def cvectors(L,R,ix,geom):
    Z=A(np.vstack((x,y[list(ix)])) for x,y in zip(L.v,R.v))
    u=Z[:,::2].T;v=Z[:,1::2].T;B=u[:,:,None]*v[:,None,:]-v[:,:,None]*u[:,None,:]
    I=geom.C.u6;h0=B[:,I[0],I[1]];H=(h0@geom.C.hp.reshape(15,-1)).reshape(6,15,15)
    form=np.zeros((6,6),dtype=int);form[:4,:4]=geom.J.K.J4
    z=B[:,None]@form@B[None,:]
    v2=(z+z.swapaxes(0,1))[:,:,I[0],I[1]].reshape(36,15)
    return ((h0@H)@v2.T).reshape(-1)
