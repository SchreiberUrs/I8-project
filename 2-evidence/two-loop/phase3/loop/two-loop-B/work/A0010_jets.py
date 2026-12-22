"""Exact bivariate first jets, over Q for small matrices and over Z for
the vectorized determinant contraction. Coordinates are (1,t,c,t*c)."""
from fractions import Fraction as F
from math import lcm
import numpy as np
from A0010_sew import V,J,coefficients,combinations,prod,pf,momentum
def packed(a):
    return a if isinstance(a,Jet) else Jet(a)
class Jet:
    __slots__=('q',)
    def __init__(self,a=0,b=0,c=0,d=0):self.q=(a,b,c,d)
    def __eq__(self,b):return self.q==packed(b).q
    def __bool__(self):return any(self.q)
    def __add__(self,b):return Jet(*(x+y for x,y in zip(self.q,packed(b).q)))
    __radd__=__add__
    def __neg__(self):return Jet(*(-a for a in self.q))
    def __sub__(self,b):return self+-packed(b)
    def __rsub__(self,b):return packed(b)+-self
    def __mul__(self,b):
        x,y,z,w=self.q;a,e,c,d=packed(b).q
        return Jet(x*a,x*e+y*a,x*c+z*a,x*d+w*a+y*c+z*e)
    __rmul__=__mul__
    def inv(self):
        a,b,c,d=self.q;i=F(1)/a
        return Jet(i,-b*i*i,-c*i*i,2*b*c*i**3-d*i*i)
    def __truediv__(self,b):return self*packed(b).inv()
    def __rtruediv__(self,b):return self.inv()*b
    def __pow__(self,n):
        if n<0:return self.inv()**(-n)
        if not n:return Jet(1)
        if n==1:return self
        r=(self*self)**(n//2)
        return r*self if n%2 else r
    def __repr__(self):return 'Jet'+str(self.q)
def head(x):return packed(x).q[0]
def scaled(X):
    flat=[packed(x).q for x in X.flat];d=lcm(*(F(v).denominator for r in flat for v in r))
    return Arr(*[np.array([int(d*r[i]) for r in flat],dtype=object).reshape(X.shape) for i in range(4)]),d
class Arr:
    def __init__(self,*v):self.a=v
    def map(self,f):return Arr(*(f(x) for x in self.a))
    def __getitem__(self,k):return self.map(lambda a:a[k])
    def reshape(self,*s):return self.map(lambda x:x.reshape(*s))
    def flatten(self):return self.map(lambda x:x.flatten())
    def transpose(self,*s):return self.map(lambda x:x.transpose(*s))
    def swapaxes(self,*s):return self.map(lambda x:x.swapaxes(*s))
    @property
    def T(self):return self.map(lambda x:x.T)
    def __add__(self,b):return Arr(*(x+y for x,y in zip(self.a,b.a)))
    def __sub__(self,b):return Arr(*(x-y for x,y in zip(self.a,b.a)))
    def bil(self,b,f):
        if not isinstance(b,Arr):return self.map(lambda x:f(x,b))
        x,y,z,w=self.a;a,e,c,d=b.a
        return Arr(f(x,a),f(x,e)+f(y,a),f(x,c)+f(z,a),f(x,d)+f(w,a)+f(y,c)+f(z,e))
    def __mul__(self,b):return self.bil(b,lambda x,y:x*y)
    def __matmul__(self,b):return self.bil(b,lambda x,y:x@y)
    def sum(self):return Jet(*(np.sum(x) for x in self.a))
def vectors(L,R):
    Z=Arr(*(np.vstack((x,y)) for x,y in zip(L.a,R.a)))
    u=Z[:,::2].T;v=Z[:,1::2].T;B=u[:,:,None]*v[:,None,:]-v[:,:,None]*u[:,None,:]
    I=V.C.u6;h=B[:,I[0],I[1]];H=(h@V.C.hp.reshape(15,-1)).reshape(6,15,15);vh=h@H
    form=np.zeros((6,6),dtype=int);form[:4,:4]=V.J.K.J4
    z=B[:,None]@form@B[None,:]
    v2=(z+z.swapaxes(0,1))[:,:,I[0],I[1]].reshape(36,15)
    zz=z[:,:,None]@form@B[None,None,:]
    v3=(zz+zz.transpose(2,1,0,3,4))[:,:,:,I[0],I[1]].reshape(216,15)
    return {k:v.flatten() for k,v in zip('TCDE',(vh@h.T,vh@v2.T,vh@v3.T,v2@H@v2.T))}
def drop(rows,lin,n):
    rows=rows.copy();lin=lin.copy();h=Jet(1)
    for i in range(n):
        k=next((j for j in range(i,len(rows)) if head(lin[j,i])),None)
        if k is None:return Jet(),rows[:0]
        if k!=i:
            rows[[i,k]]=rows[[k,i]];lin[[i,k]]=lin[[k,i]];h=-h
        d=lin[i,i];h*=d
        for j in range(i+1,len(rows)):
            q=packed(lin[j,i])/d
            if q:
                rows[j]-=rows[i]*q;lin[j]-=lin[i]*q
    return h,rows[n:]
def value(L,rows,source=True):
    JL=np.kron(np.eye(6,dtype=int),J)
    h,R=drop(rows,rows@JL@L.T,4)
    if not h:return [Jet() for i in range(9)]
    assert not np.any(R@JL@R.T)
    li,dl=scaled(L);rr,dr=scaled(R);forms=vectors(li,rr)
    dens={k:dl**n*dr**2 for k,n in zip('TCDE',(4,6,8,8))}
    pp=[momentum(L[:,2*i:2*i+2]) for i in range(6)]
    ss=[pf(x+y) for x in pp for y in pp];forms['s'],dens['s']=scaled(np.array(ss,dtype=object))
    vals=[Jet() for i in range(9)]
    for cc,word in coefficients():
        if not any(cc):continue
        v=None;den=1
        for k,pm in word:
            e=forms[k][pm];v=e if v is None else v*e;den*=dens[k]
        term=v.sum()/den
        for i,q in enumerate(cc):
            if q:vals[i]-=term*q
    if source:
        for A in V.J.tri[:10]:
            B=tuple(i for i in range(6) if i not in A)
            sides=[[ss[6*i+j] for i,j in combinations(u,2)] for u in (A,B)];m=sum(sides[0])
            assert m==sum(sides[1]) and head(m)
            src=sum(2*prod(q)-m*sum(x*y for x,y in combinations(q,2)) for q in sides)
            raw=[Jet(*(a[36*i+6*j+k] for a in forms['T'].a))/dens['T'] for i,j,k in (A,B)]
            vals[0]-=src*sum(r**4 for r in raw)/(2*m)
    return [h**4*v for v in vals]
