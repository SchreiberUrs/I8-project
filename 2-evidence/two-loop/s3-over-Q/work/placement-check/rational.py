"""Exact rational theta weights. Common denominators are introduced before integration."""
import ctypes,itertools,math,os
from fractions import Fraction
from functools import lru_cache
import numpy as np
from independent import ROOT,MOM,POLS,colors,jac

def oddfactor(n):
    return math.prod(range(1,n+1,2))
DIGITS=7
BASE=1<<30
CALLBACK=ctypes.CFUNCTYPE(ctypes.c_int,ctypes.c_uint64,ctypes.POINTER(ctypes.c_int32))

def functional(place,change_measure):
    m=tuple(map(len,place))
    powers=tuple(5-n+int(change_measure and a==0) for a,n in enumerate(m))
    angular_den=oddfactor(2*(sum(powers)+8)+1)
    common=4*math.factorial(18)*angular_den
    prefix=[np.vstack((np.zeros(5,dtype=int),np.cumsum(MOM[list(path)],axis=0))).tolist() for path in place]
    active=[tuple(a for a in range(3) if any(row[i] for row in prefix[a])) for i in range(5)]
    factorial=math.factorial
    @lru_cache(None)
    def h(a,j,alpha):
        if not sum(alpha):return 1
        if not j:return 0
        v=h(a,j-1,alpha)
        for i,n in enumerate(alpha):
            if n and prefix[a][j][i]:
                sub=list(alpha);sub[i]-=1
                v+=prefix[a][j][i]*h(a,j,tuple(sub))
        return v
    @lru_cache(None)
    def path(a,alpha):
        nprod=math.prod(factorial(i) for i in alpha)
        return nprod*h(a,m[a],alpha),factorial(m[a]+sum(alpha))
    @lru_cache(None)
    def xmoment(e,d):
        if any(d):
            a=next(i for i,n in enumerate(d) if n)
            low=list(d);low[a]-=1
            high=list(e);high[a]+=1
            return xmoment(tuple(high),tuple(low))-xmoment(e,tuple(low))
        ex=[i+j for i,j in zip(e,powers)]
        return angular_den//oddfactor(2*sum(ex)+1)*math.prod(oddfactor(2*i-1) for i in ex)
    @lru_cache(None)
    def factor3(a,b,c):
        vals=[path(i,k) for i,k in enumerate((a,b,c))]
        den=math.prod(d for n,d in vals)
        return math.prod(n for n,d in vals)*(factorial(18)//den)
    def moment(key):
        variables=[divmod(v,5) for v in range(15) for _ in range((key>>(4*v))&15)]
        assert len(variables)<=8
        # Distinct assignments of factors in the expansion of each y_j.
        # Repeated factors intentionally occur with their multiplicities.
        acc=0
        for origins in itertools.product(*(active[i] for r,i in variables)):
            alpha=[[0]*5 for _ in range(3)];e=[0]*3;d=[0]*3
            for (r,i),a in zip(variables,origins):
                alpha[a][i]+=1
                (d if r==a else e)[r]+=1
            weight=factor3(*map(tuple,alpha))
            if weight:acc+=weight*xmoment(tuple(e),tuple(d))
        return acc
    return common,moment

def evaluate_exact(shape,place,vectors=(8,9),rows=slice(None),measure=False):
    flat=tuple(l for path in place for l in path)
    lens=np.int32(shape)-1
    pats=np.array([[v,*sum(colors(tuple(shape),flat.index(v)),[])] for v in vectors],dtype=np.int32)
    common,moment=functional(place,measure)
    @CALLBACK
    def supply(key,ptr):
        try:
            v=moment(key);sg=1 if v>=0 else -1;v=abs(v)
            for i in range(DIGITS):
                v,r=divmod(v,BASE);ptr[i]=sg*r
            return int(v!=0)
        except BaseException as exc:
            print("exact moment error",repr(exc),flush=True);return 1
    lib=ctypes.CDLL(str(ROOT/os.environ.get("PLACEMENT_EXACT_LIB","independent_exact.so")))
    lib.exact_setup.argtypes=[CALLBACK];lib.exact_setup(supply)
    lib.exact_results.restype=ctypes.POINTER(ctypes.c_int64)
    arr=np.ctypeslib.ndpointer(dtype=np.int32,flags="C_CONTIGUOUS")
    lib.evaluate.argtypes=[arr,arr,arr,arr,ctypes.c_int,arr,ctypes.c_int,ctypes.c_int,arr]
    inputs=np.ascontiguousarray(POLS[rows]);dummy=np.zeros((len(vectors),len(inputs)),dtype=np.int32)
    lib.evaluate(lens,np.int32(flat),MOM,inputs,len(inputs),pats,len(vectors),int(measure),dummy)
    result=np.ctypeslib.as_array(lib.exact_results(),shape=(2*262*DIGITS,)).reshape(2,262,DIGITS)
    weight=jac(place)*(-1)**int(lens[1])
    return [[Fraction(weight*sum(int(v)*BASE**i for i,v in enumerate(row)),common) for row in orient[:len(inputs)]] for orient in result[:len(vectors)]]


