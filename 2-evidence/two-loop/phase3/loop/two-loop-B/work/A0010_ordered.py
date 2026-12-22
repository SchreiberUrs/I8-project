"""Analytic lower-ideal Taylor arithmetic before iterated Laurent division
on an ordered soft chart. The blow-up coordinates are cumulative powers
(t,s1,s2,s3) -> (t,t+s1,t+s1+s2,t+s1+s2+s3) on exponents. The
indicated expansions have t innermost, then the remaining labels in order."""
from functools import cache
from itertools import product
from math import prod
import numpy as np
import A0010_modjet as F
import A0010_native as native
orig_setring=F.setring
def cumul(x):return tuple(int(v) for v in np.cumsum(x))
@cache
def layout(caps):
    cs=[]
    def ext(v,total):
        i=len(v)
        if i==len(caps):cs.append(tuple(v));return
        for a in range(caps[i]-total+1):ext(v+[a],total+a)
    ext([],0);id={c:i for i,c in enumerate(cs)};a=[];b=[];p=[]
    for c in cs:
        p.append(len(a))
        for x in product(*(range(n+1) for n in c)):
            a.append(id[x]);b.append(id[tuple(v-y for v,y in zip(c,x))])
    return cs,np.array(a,dtype=np.int32),np.array(b,dtype=np.int32),np.array(p,dtype=np.int32)
def setregion(shape):
    global box,caps
    box=tuple(shape);tau=cumul(shape);caps=tuple(x+d for x,d in zip(tau,(0,0,2,4)))
    F.coords,F.A,F.B,F.ptr=layout(caps);F.N=len(F.coords);F.shape_=caps
    F.unit=np.zeros(F.N,dtype=np.int64);F.unit[0]=1
    starts=np.r_[F.ptr,np.int32(len(F.A))]
    F.dots=[(F.A[l:r],F.B[l:r]) for l,r in zip(starts,starts[1:])]
    assert max(map(lambda p:len(p[0]),F.dots))*(F.P-1)**2<2**63
    # native.dense validates every input tensor and uses this ring's actual
    # Cauchy pairs. This replacement is process-local and is restored below.
    native.sparse=lambda _: (starts,F.A,F.B)
@cache
def shifted(caps,key):
    cs=layout(caps)[0];id={c:i for i,c in enumerate(cs)};a=[];b=[]
    for i,c in enumerate(cs):
        d=tuple(x+y for x,y in zip(key,c))
        if d in id:a.append(id[d]);b.append(i)
    return np.asarray(a,dtype=np.int32),np.asarray(b,dtype=np.int32)
def matmul(x,y):
    if x.ndim==y.ndim==1:
        xx=np.flatnonzero(x);yy=np.flatnonzero(y)
        if len(yy)<len(xx):x,y,xx=y,x,yy
        if not len(xx):return np.zeros(F.N,np.int64)
        if len(xx)==1 and xx[0]==0:return x[0]*y%F.P
        if len(xx)<=12:
            ans=np.zeros(F.N,np.int64)
            for i in xx:
                u,v=shifted(caps,F.coords[i]);ans[u]+=x[i]*y[v]
            return ans%F.P
    return native.dense(x,y)
class Ordered:
    def __enter__(self):
        self.saved=(F.setring,F.mul,native.sparse)
        F.setring=setregion;F.mul=matmul
        return self
    def __exit__(self,*exc):F.setring,F.mul,native.sparse=self.saved

def quotient(numer,den,alpha):
    # d is the componentwise minimum exponent of the transformed physical
    # mass. Its coefficient must be a unit. Check that the analytic region
    # contains the entire numerator and denominator boxes used below.
    den=np.asarray(den,np.int64);ny=np.array([cumul(c) for c in F.coords],dtype=np.int32)
    nz=np.flatnonzero(den)
    if not len(nz):raise ValueError('mass vanishes on the selected ordered jet')
    d=ny[nz].min(axis=0)
    ids=np.flatnonzero(np.all(ny==d,axis=1))
    if not len(ids) or not den[ids[0]]:raise ValueError('non-monomial unit chart')
    cap=np.array(cumul(alpha))+d
    if np.any(cap+d>caps):raise ValueError(('insufficient analytic precision',cap+d,caps))
    sz=tuple(cap+1);N=prod(map(int,sz));strides=np.array([prod(sz[i+1:]) for i in range(len(sz))],dtype=np.int64)
    # A sparse coefficient recurrence of an inverse unit. np.dot is an
    # exact int64 sum under N*(p-1)^2<2^63. The order is lexicographic.
    n0=np.zeros(N,np.int64);ok=np.all(ny<=cap,axis=1)
    n0[ny[ok]@strides]=numer[ok]
    h=int(den[ids[0]]);di=pow(h,-1,F.P)
    dd=ny[nz]-d;good=np.any(dd,axis=1)&np.all(dd<=cap,axis=1)
    sh=dd[good];cf=den[nz[good]];off=sh@strides
    assert N*(F.P-1)**2<2**63
    for i,a in enumerate(product(*(range(int(v)) for v in sz))):
        ok=np.all(sh<=a,axis=1)
        n0[i]=(int(n0[i])-int(cf[ok]@n0[i-off[ok]]))*di%F.P
    return int(n0[-1]),d.tolist()
def check():
    vals=[]
    with Ordered():
        for shape in [(2,0,1,2),(1,2,1,1),(2,2,3,1)]:
            F.setring(shape);a,b,c,d=[F.var(i) for i in range(4)]
            rng=np.random.default_rng(297)
            x=F.Q(rng.integers(0,F.P,F.N,dtype=np.int64));p=F.coords.index(shape)
            for div in [d-2*c+3*a+b*d,c*d+b*c+a*b,a+c*(1+b)]:
                y,caps0=quotient((x*div).v,div.v,shape)
                assert y==x.v[p]
                vals.append((shape,F.N,caps0,y))
    return vals
if __name__=='__main__':print(check())

