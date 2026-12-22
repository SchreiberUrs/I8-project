"""Integral rectangular arrays; common scale factors accompany the six-wave contraction."""
from B6_ratjet import np,fmpz_mat
import B6_ratjet as J
from functools import cache
def pack(a):
    z,d=J.integers(a);return np.stack(z.v),d
def balance(x,y):
    if x.ndim<y.ndim:x=x.reshape((J.N,)+(1,)*(y.ndim-x.ndim)+x.shape[1:])
    if y.ndim<x.ndim:y=y.reshape((J.N,)+(1,)*(x.ndim-y.ndim)+y.shape[1:])
    return x,y
def mul(x,y):
    x,y=balance(x,y);s=np.broadcast_shapes(x.shape[1:],y.shape[1:])
    out=np.zeros((J.N,*s),dtype=object)
    for k,ij in enumerate(J.dots):
        for i,j in ij:out[k]+=x[i]*y[j]
    return out
def mm(x,y):
    a,b=x.shape[1:];bb,c=y.shape[1:];assert b==bb
    if a*b*c<512:
        r=np.zeros((J.N,a,c),dtype=object)
        for k,ij in enumerate(J.dots):
            for i,j in ij:r[k]+=x[i]@y[j]
        return r
    xm=[fmpz_mat(v.tolist()) if np.any(v) else None for v in x]
    ym=[fmpz_mat(v.tolist()) if np.any(v) else None for v in y]
    out=[]
    for ij in J.dots:
        terms=[xm[i]*ym[j] for i,j in ij if xm[i] is not None and ym[j] is not None]
        out.append(np.array(sum(terms[1:],terms[0]).tolist(),dtype=object) if terms else np.zeros((a,c),dtype=object))
    return np.stack(out)
def batched(x,y):
    x,y=balance(x,y);s=np.broadcast_shapes(x.shape[1:-2],y.shape[1:-2])
    r=np.zeros((J.N,*s,x.shape[-2],y.shape[-1]),dtype=object)
    for k,ij in enumerate(J.dots):
        for i,j in ij:r[k]+=x[i]@y[j]
    return r
def prodconst(a,b):
    orig=a.shape[:-1]
    aa=fmpz_mat(a.reshape(-1,a.shape[-1]).tolist());bb=fmpz_mat(b.tolist())
    return np.array((aa*bb).tolist(),dtype=object).reshape(*orig,b.shape[1])
def cachedscale(scriptfn,den,positive_bound):
    # Only a replay helper, not a proof of an exact formula.
    a=scriptfn();return [np.array([((int(v)*den+32768)%65537)-32768 for v in z.flat],dtype=object).reshape(z.shape) for z in a]

