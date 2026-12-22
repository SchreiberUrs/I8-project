"""Exact scalar jets with the two outer variables packed in a truncated FLINT polynomial."""
from B6_Q_order import ring,J,R,np,fmpq
from flint import fmpq_poly
from contextlib import contextmanager
from fractions import Fraction
def rat(x):
    if isinstance(x,Fraction):return fmpq(x.numerator,x.denominator)
    if isinstance(x,np.integer):return fmpq(int(x))
    return fmpq(x)
class Packed:
    __slots__=('d','cache')
    def __init__(self,v):
        d={}
        for q,(ij,h) in zip(v,positions):
            if q:
                if ij not in d:d[ij]=fmpq_poly()
                d[ij][h]=rat(q)
        self.d=d;self.cache=None
    @classmethod
    def new(cls,d):
        q=object.__new__(cls);q.d=d;q.cache=None;return q
    @property
    def v(self):
        if self.cache is None:self.cache=tuple(self.d[ij][h] if ij in self.d else 0 for ij,h in positions)
        return self.cache
    def __bool__(self):return bool(self.d)
    def __eq__(self,y):return self.d==const(y).d
    def __neg__(self):return Packed.new({i:-q for i,q in self.d.items()})
    def __add__(self,y):
        d=self.d.copy()
        for i,q in const(y).d.items():
            if i in d:
                q=d[i]+q
                if not q:del d[i];continue
            d[i]=q
        return Packed.new(d)
    __radd__=__add__
    def __sub__(self,y):return self+(-const(y))
    def __rsub__(self,y):return const(y)+(-self)
    def __mul__(self,y):
        if not isinstance(y,Packed):
            v=rat(y)
            return Packed.new({i:q*v for i,q in self.d.items()} if v else {})
        d={}
        for (a,b),p in self.d.items():
            for (i,j),q in y.d.items():
                ab=(a+i,b+j);cap=lengths.get(ab)
                if not cap:continue
                z=p.mul_low(q,cap)
                if z:d[ab]=d[ab]+z if ab in d else z
        return Packed.new({i:q for i,q in d.items() if q})
    __rmul__=__mul__
    def inv(self):
        x=const(1/head(self));d=1
        while d<=totalcap:x=x*(2-self*x);d*=2
        return x
    def __truediv__(self,y):return self*const(y).inv()
    def __rtruediv__(self,y):return self.inv()*y
    def __pow__(self,n):
        if n<0:return self.inv()**(-n)
        if not n:return const(1)
        if n==1:return self
        x=(self*self)**(n//2);return x*self if n&1 else x
def const(v):
    if isinstance(v,Packed):return v
    a=rat(v);return Packed.new({(0,0):fmpq_poly([a])} if a else {})
def head(v):
    q=const(v).d.get((0,0));return q[0] if q else fmpq(0)
def var(*inc):
    v=[int(p==tuple(inc)) for p in J.coords];return Packed(v)
@contextmanager
def packed_ring(j,order):
    global lengths,positions,totalcap
    save=(R.const,R.variable,R.Q,R.h,J.Q,J.h)
    with ring(j,order) as meta:
        original=J.setring
        def install(sh):
            global lengths,positions,totalcap
            original(sh);caps=meta['caps'];totalcap=caps[3];B=totalcap+1
            local=[k for k in range(3,7) if k!=j];oo=[k for k in order if k!=j]
            ix=[0,*[1+local.index(k) for k in oo]]
            lengths={(a,b):(totalcap-a-b+1)*B for a in range(caps[0]+1) for b in range(caps[1]-a+1)}
            positions=[]
            for c in J.coords:
                a,b,u,v=[c[i] for i in ix];positions.append(((a,b),(u+v)*B+u))
        J.setring=install;R.const=const;R.variable=var;R.Q=Packed;J.Q=Packed;R.h=head;J.h=head
        try:yield meta
        finally:R.const,R.variable,R.Q,R.h,J.Q,J.h=save
def check():
    import B6_exact_pull as ep
    args=(3,0,4,1,ep.XI,ep.FLAGS[0],ep.af.shortlist(3,1,0));out=[]
    for fun in (ring,packed_ring):
        with fun(3,(3,6,4,5)):
            L,G,rf,pre,s=ep.cut.frame(*args)
            out.append([[J.const(z).v for z in a.flat] for a in (L,G,rf(4,0),np.array([pre,s],dtype=object))])
    assert out[0]==out[1];print('packed exact frame matches',len(out[0][0][0]))
if __name__=='__main__':check()
