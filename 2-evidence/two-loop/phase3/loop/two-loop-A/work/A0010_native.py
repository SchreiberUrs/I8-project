"""Auditable native version of the dense component product in modjet.
A zeroed, disjoint destination accumulates signed 64-bit sums. Canonical
input residues give the explicit no-overflow bound below."""
from pathlib import Path
from functools import cache
from math import prod
import ctypes as C
import numpy as np
import A0010_modjet as F

old=F.mul
try:
    lib=C.CDLL(str(Path(__file__).with_name('A0010_jetllvm.dll')))
except OSError:
    lib=None  # release packaging (as in the G2 audit sandbox): no Windows DLL -> pure NumPy product F.mul
def array_arg(t):
    return np.ctypeslib.ndpointer(dtype=t,flags=('C_CONTIGUOUS','ALIGNED'))
kernel=lib.jet_accumulate if lib else None
if lib: kernel.argtypes=[C.c_int,C.c_int,*[array_arg(np.int32)]*3,*[array_arg(np.int64)]*3];kernel.restype=None
@cache
def sparse(shape):
    coords,a,b,p=F.layout(shape);s=np.r_[p,len(a)]
    assert len(a)<2**31 and (s[1:]-s[:-1]).max()*(F.P-1)**2<2**63
    return tuple(np.ascontiguousarray(v,dtype=np.int32) for v in (s,a,b))
def dense(x,y):
    assert x.shape[0]==y.shape[0]==F.N
    sh=np.broadcast_shapes(x.shape[1:],y.shape[1:]);W=prod(sh)
    if not W:return np.empty((F.N,*sh),dtype=np.int64)
    if W*len(F.A)<30000:return old(x,y)
    assert W<2**31
    def prepare(v):
        v=v.reshape((F.N,)+(1,)*(len(sh)+1-v.ndim)+v.shape[1:])
        # Some scalar helpers deliberately pass signed combinations.
        if v.dtype!=np.int64 or v.min()<0 or v.max()>=F.P:v=np.asarray(v%F.P,dtype=np.int64)
        return np.ascontiguousarray(np.broadcast_to(v,(F.N,*sh)),dtype=np.int64)
    a,b=prepare(x),prepare(y);out=np.zeros((F.N,*sh),dtype=np.int64)
    kernel(F.N,W,*sparse(F.shape_),a,b,out);out%=F.P
    return out
def enable():
    if lib: F.mul=dense
def verify():
    from time import perf_counter as clock
    rng=np.random.default_rng(3311);out=[]
    for shape,w,v in [((1,3,0,2),(1,21),(37,21)),((2,3,4,2),(255,),(255,)),((2,0,1,5),(),(16,13))]:
        F.setring(shape)
        x=rng.integers(-2*F.P,F.P,(F.N,*w),dtype=np.int64);y=rng.integers(0,F.P,(F.N,*v),dtype=np.int64)
        t=clock();u=old(x,y);t1=clock();z=dense(x,y);t2=clock();assert np.array_equal(z,u)
        out.append((shape,float(t1-t),float(t2-t1)))
    return out
if __name__=='__main__':print(verify())

