"""Exact rational chart in cumulative spacetime coordinates. Inverting a
unit is a finite geometric product in the truncated polynomial ring."""
from A0010_rect import fmpq
from flint import fmpq_mpoly_ctx
from A0010_ordered import cumul
from A0010_modjet import dar as modular_dar
import A0010_rect as R
from types import FunctionType
from itertools import combinations
from functools import cache
import numpy as np
ctx=fmpq_mpoly_ctx.get(('z0','z1','z2','z3'));G=ctx.gens();zero=ctx.constant(0);one=ctx.constant(1)
class Box:
    def __init__(self,caps):
        self.caps=tuple(map(int,caps));self.kill=[v**(d+1) for v,d in zip(G,self.caps)]
    def trim(self,p):
        if not p:return zero
        for t,s,k in zip(p.degrees(),self.caps,self.kill):
            if t>s:p=p%k
        return p
    def mul(self,a,b):return self.trim(a*b) if a and b else zero
    def inv(self,p):
        d=p[(0,)*len(self.caps)];assert d
        x=one-p/d;v=one
        while x:v=self.mul(v,one+x);x=self.mul(x,x)
        return v/d
class Q:
    __slots__=('p',)
    def __init__(self,p):self.p=p
    def __bool__(self):return bool(self.p)
    def __eq__(self,b):return self.p==pol(b)
    def __neg__(self):return Q(-self.p)
    def __add__(self,b):return Q(self.p+pol(b))
    __radd__=__add__
    def __sub__(self,b):return Q(self.p-pol(b))
    def __rsub__(self,b):return Q(pol(b)-self.p)
    def __mul__(self,b):return Q(ring.mul(self.p,b.p)) if isinstance(b,Q) else Q(self.p*fmpq(int(b.numerator),int(b.denominator)))
    __rmul__=__mul__
    def inv(self):return Q(ring.inv(self.p))
    def __truediv__(self,b):return self*const(b).inv()
    def __rtruediv__(self,b):return self.inv()*b
    def __pow__(self,n):
        if n<0:return self.inv()**-n
        if n==0:return Q(one)
        if n==1:return self
        x=(self*self)**(n//2);return x*self if n%2 else x
def pol(x):
    if isinstance(x,Q):return x.p
    if isinstance(x,np.integer):x=int(x)
    return ctx.constant(fmpq(int(x.numerator),int(x.denominator)))
def const(x):return x if isinstance(x,Q) else Q(pol(x))
def h(x):return pol(x)[(0,)*len(G)]
def setring(shape):
    global ring,box
    box=tuple(shape);ring=Box(tuple(a+b for a,b in zip(cumul(shape),(0,0,2,4))))
def var(i):
    return Q(ring.trim(ctx.term(1,tuple(int(j>=i) for j in range(4)))))
det=FunctionType(R.det.__code__,dict(np=np,const=const,h=h))
det.__globals__['det']=det
reduce=FunctionType(R.reduce.__code__,dict(np=np,const=const,h=h));reduce.__defaults__=(None,)
coordinate=FunctionType(R.coordinate.__code__,dict(np=np,reduce=reduce))
def solve3(a,v):
    for ix in combinations(range(4),3):
        m=a[list(ix)];d=det(m)
        if not h(d):continue
        iv=const(d).inv();z=[]
        for i in range(3):
            q=m.copy();q[:,i]=v[list(ix)];z.append(const(det(q))*iv)
        assert np.array_equal(a@z,v);return z
    raise ValueError('no regular compensator')
dar=FunctionType(modular_dar.__code__,dict(np=np,reduce=reduce,h=h,const=const,combinations=combinations))
def termsdet(M,box):
    @cache
    def det0(rows,cs):
        if not rows:return one
        return sum(((-1)**(len(rows)-1-i)*box.mul(M[rows[-1],j],det0(rows[:-1],cs[:i]+cs[i+1:])) for i,j in enumerate(cs) if M[rows[-1],j]),zero)
    return det0

