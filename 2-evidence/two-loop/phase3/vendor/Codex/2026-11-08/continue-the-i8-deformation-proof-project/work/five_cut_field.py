"""Characteristic-zero separable quadratic algebras, including towers for nested cuts."""
from fractions import Fraction as Q
import numpy as np
class Quadratic:
    __slots__=('u','v','parent')
    def __init__(self,u,v):
        self.u,self.v=u,v
        self.parent=u.ring if isinstance(u,Elem) else (v.ring if isinstance(v,Elem) else None)
    def __call__(self,a=0,b=0):
        if isinstance(a,Elem) and a.ring is self:
            if b:raise ValueError('unexpected coefficient')
            return a
        return Elem(self,self.parent(a) if self.parent else Q(a),self.parent(b) if self.parent else Q(b))
class Elem:
    __slots__=('ring','a','b')
    def __init__(self,R,a,b):self.ring,self.a,self.b=R,a,b
    def pair(self,y):
        if isinstance(y,Elem) and y.ring is self.ring:return y.a,y.b
        try:v=self.ring(y)
        except (ValueError,TypeError):return None
        return v.a,v.b
    def __add__(self,y):
        if isinstance(y,Elem) and y.ring.parent is self.ring:return y+self
        if isinstance(y,np.ndarray):return NotImplemented
        q=self.pair(y)
        if q is None:return NotImplemented
        return Elem(self.ring,self.a+q[0],self.b+q[1])
    __radd__=__add__
    def __neg__(self):return Elem(self.ring,-self.a,-self.b)
    def __sub__(self,y):return self+(-y)
    def __rsub__(self,y):return (-self)+y
    def __mul__(self,y):
        if isinstance(y,Elem) and y.ring.parent is self.ring:return y*self
        if isinstance(y,np.ndarray):return NotImplemented
        q=self.pair(y)
        if q is None:return NotImplemented
        a,b=self.a,self.b;c,d=q;r=self.ring
        if not b:return Elem(r,a*c,a*d)
        if not d:return Elem(r,c*a,c*b)
        t=b*d
        return Elem(r,a*c+t*r.u,a*d+b*c+t*r.v)
    __rmul__=__mul__
    def inv(self):
        h=self.a+self.b*self.ring.v;n=self.a*h-self.b*self.b*self.ring.u
        if not n:raise ValueError('zero divisor in split quadratic')
        return Elem(self.ring,h/n,-self.b/n)
    def __truediv__(self,y):
        if isinstance(y,Elem) and y.ring.parent is self.ring:return y.ring(self)*y.inv()
        if isinstance(y,Elem) and y.ring is not self.ring:
            p=self.pair(y)
            if p is None:return NotImplemented
        return self*self.ring(y).inv()
    def __rtruediv__(self,y):return self.inv()*y
    def __pow__(self,n):
        if n<0:return self.inv()**(-n)
        r=self.ring(1);a=self
        while n:
            if n%2:r=r*a
            n//=2
            if n:a=a*a
        return r
    def __bool__(self):return bool(self.a) or bool(self.b)
    def __eq__(self,y):
        q=self.pair(y)
        return q is not None and self.a==q[0] and self.b==q[1]
    def __repr__(self):return f'({self.a} + z*{self.b})'
