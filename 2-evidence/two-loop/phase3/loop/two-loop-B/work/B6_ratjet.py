"""Rectangular rational geometry and exact sparse integer Taylor convolution."""
from A0010_sew import F as Fr,np
import A0010_rect as R
from flint import fmpq,fmpz_mat
from itertools import combinations,product
from math import lcm
Q=R.Q
def setring(shape):
    global N,coords,shape_,dots,unit
    R.D=shape_=tuple(shape);coords=R.coords(shape_);N=len(coords);dots=R.pairs(shape_)
    unit=np.zeros(N,dtype=object);unit[0]=1
def const(x):
    if isinstance(x,np.integer):x=int(x)
    return R.const(x)
def var(i):
    if not shape_[i]:return const(0)
    return R.variable(*(int(i==j) for j in range(len(shape_))))
h=R.h;reduce=R.reduce;det3=R.det
def solve3(a,v):
    for ix in combinations(range(4),3):
        m=a[list(ix)];d=R.det(m)
        if not h(d):continue
        z=[]
        for i in range(3):
            q=m.copy();q[:,i]=v[list(ix)];z.append(const(R.det(q))/d)
        assert np.array_equal(a@z,v);return z
    raise ValueError('degenerate compensation chart')
def dar(L,J):
    rr,_=R.coordinate(L,J);r=list(rr);ps=[];qs=[]
    for _ in range(2):
        i,j=next((i,j) for i,j in combinations(range(len(r)),2) if h(r[i]@J@r[j]))
        u=r[i];v=r[j]*const(u@J@r[j]).inv();ps.append(u);qs.append(v)
        r=[w-v*(u@J@w)+u*(v@J@w) for k,w in enumerate(r) if k not in (i,j)]
    r=np.array(ps+qs,dtype=object)
    I=np.eye(2,dtype=int);jr=np.block([[0*I,I],[-I,0*I]])
    assert np.array_equal(r@J@r.T,jr) and not np.any(r@J@L.T)
    return r,J@r.T@(-jr)
def integers(v):
    return R.array(np.asarray(v,dtype=object))
def scalar(v):return Q(tuple(v))

