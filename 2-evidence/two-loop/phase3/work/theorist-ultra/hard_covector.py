"""Contract all released integer neutral fixture weights before evaluating a cubic."""
from functools import lru_cache
from hashlib import sha256
from itertools import combinations,product
from collections import Counter
import hard_centre as hc
import numpy as np
from fractions import Fraction as Q


def coords(h,d):
    i=next(j for j in range(4) if h[j])
    v=tuple(Q(d[j])-Q(h[j]*d[i],h[i]) for j in range(4) if j!=i)
    assert all(x.denominator==1 for x in v)
    return tuple(map(int,v))


def tensor():
    h=hc.geom()
    z=[0]*3**8
    for _,row,weight in hc.fixtures():
        a=[coords(h[i],row[2][i]) for i in range(8)]
        vals=[1]
        for v in a: vals=[x*y for x in vals for y in v]
        for j,c in enumerate(vals):
            if c: z[j]+=c*weight
    return np.array(z,dtype=object).reshape((3,)*8)


def symmetric(z):
    zz=z+z.swapaxes(0,1)
    return zz+zz.swapaxes(2,3)


def flatten(z,I):
    out=tuple(I)+tuple(i for i in range(8) if i not in I)
    return np.transpose(z,out).reshape((3**len(I),3**(8-len(I))))


def rank(A,p):
    M=np.array(A%p,dtype=np.int64)
    steps=0
    for j in range(M.shape[1]):
        loc=np.flatnonzero(M[steps:,j])
        if not len(loc): continue
        i=steps+loc[0]
        M[[i,steps]]=M[[steps,i]]
        M[steps]=(M[steps]*pow(int(M[steps,j]),-1,p))%p
        v=M[:,j].copy()
        v[steps]=0
        M=(M-v[:,None]*M[steps])%p
        steps+=1
        if steps==M.shape[0]: break
    return steps


def digest(z):
    return sha256(("\n".join(str(c) for c in z.flat)+"\n").encode()).hexdigest()


if __name__=="__main__":
    for path,hsh in hc.PINS.items(): assert sha256(path.read_bytes()).hexdigest()==hsh
    z=tensor(); q=symmetric(z)
    print("raw and fourfold symmetrized tensor",[(np.count_nonzero(v),digest(v)) for v in (z,q)])
    parts=list(combinations(range(8),4))
    for p in (1009,1013):
        for v in (z,q):
            cc=Counter(rank(flatten(v,I),p) for I in parts)
            print(p,"symmetrized" if v is q else "raw",sorted(cc.items()),flush=True)

