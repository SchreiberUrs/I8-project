"""Exact radial Laurent series over Q(x,y,e). The two ratio variables survive
until the final two iterated Laurent extractions; e is the marked velocity."""
from A0011_velocity_source import central
from flint import fmpq_mpoly_ctx, fmpq
from functools import cache
ctx=fmpq_mpoly_ctx.get(('x','y','e'))
x,y,e=ctx.gens()
def pol(a):return a if type(a)==type(x) else ctx.constant(a)
class Rat:
    __slots__=('n','d')
    def __init__(self,n=0,d=1):
        n,d=pol(n),pol(d);assert d
        # Only the value and the first physical velocity are used.  Working in
        # the dual-number ring avoids introducing irrelevant moving pole factors.
        if n and n.degrees()[2]>1:n=n%(e*e)
        if d.degrees()[2]>0:
            d0=d.subs({2:0});d1=d.derivative(2).subs({2:0});assert d0
            n=(n*(d0-e*d1))%(e*e);d=d0*d0
        if not n:self.n,self.d=pol(0),pol(1);return
        if d!=1:
            g=n.gcd(d);n=n//g;d=d//g
            a=d.leading_coefficient();n=n/a;d=d/a
        self.n,self.d=n,d
    def __bool__(self):return bool(self.n)
    def __neg__(self):return Rat(-self.n,self.d)
    def __add__(self,b):
        b=r(b)
        if not self:return b
        if not b:return self
        return Rat(self.n*b.d+b.n*self.d,self.d*b.d)
    __radd__=__add__
    def __sub__(self,b):return self+-r(b)
    def __rsub__(self,b):return r(b)+-self
    def __mul__(self,b):
        b=r(b)
        if not self or not b:return ZERO
        return Rat(self.n*b.n,self.d*b.d)
    __rmul__=__mul__
    def __truediv__(self,b):
        b=r(b);return Rat(self.n*b.d,self.d*b.n)
    def __rtruediv__(self,b):return r(b)/self
    def __str__(self):return str(self.n) if self.d==1 else f'({self.n})/({self.d})'
def r(n):return n if isinstance(n,Rat) else Rat(n)
ZERO=Rat();ONE=Rat(1)
class Series:
    def __init__(self,low,fn):
        self.low=low;self.co=cache(fn)
    def at(self,k):return self.co(k) if k>=self.low else ZERO
    def __neg__(self):return Series(self.low,lambda k:-self.at(k))
    def __add__(self,b):
        b=s(b);return Series(min(self.low,b.low),lambda k:self.at(k)+b.at(k))
    __radd__=__add__
    def __sub__(self,b):return self+-s(b)
    def __rsub__(self,b):return s(b)+-self
    def __mul__(self,b):
        b=s(b)
        return Series(self.low+b.low,lambda k:sum((self.at(h)*b.at(k-h) for h in range(self.low,k-b.low+1)),ZERO))
    __rmul__=__mul__
    def order(self):
        for k in range(self.low,16):
            if self.at(k):return k
        raise ValueError('identically zero or high-order denominator')
    def inv(self):
        n=self.order();v=self.at(n)
        def coef(k):
            if k==-n:return ONE/v
            return -sum((self.at(i)*out.at(k+n-i) for i in range(n+1,k+2*n+1)),ZERO)/v
        out=Series(-n,coef);return out
    def __truediv__(self,b):return self*s(b).inv()
    def __rtruediv__(self,b):return self.inv()*b
    def __pow__(self,n):
        if n<0:return self.inv()**-n
        if not n:return s(1)
        if n==1:return self
        a=(self*self)**(n//2);return a*self if n%2 else a
    def shift(self,n):return Series(self.low+n,lambda k:self.at(k-n))
    def tighten(self,n):
        assert all(not self.at(k) for k in range(self.low,n))
        return Series(n,self.at)
def s(a):
    if isinstance(a,Series):return a
    a=r(a);return Series(0,lambda k:a if k==0 else ZERO)
def grouped(p,i):
    z={}
    for mon,v in p.terms():
        m=list(mon);k=m[i];m[i]=0;z[k]=z.get(k,pol(0))+ctx.term(v,tuple(m))
    return z
def getcoef(a,i,k):
    if not a:return ZERO
    a0=grouped(a.n,i);b=grouped(a.d,i);n=min(b);A=min(a0)-n
    co={}
    for j in range(A,k+1):
        co[j]=(r(a0.get(j+n,0))-sum((v*co.get(j+n-d,ZERO) for d,q in b.items() if d>n for v in [r(q)]),ZERO))/r(b[n])
    return co.get(k,ZERO)
def extract(a,p,q,deriv):
    return getcoef(getcoef(getcoef(a,2,deriv),0,p),1,q)

