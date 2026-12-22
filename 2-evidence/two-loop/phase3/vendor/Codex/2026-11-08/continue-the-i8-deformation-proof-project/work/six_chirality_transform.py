"""Split a five-plane SU(4) exterior wave into the two true six-plane chiralities."""
from itertools import product,combinations
from fractions import Fraction as Q
from functools import cache
from math import prod
import numpy as np
import seven_six_dimensional_triple_map as T

def add(z,k,v):
    if v:z[k]=z.get(k,0)+v
    if k in z and not z[k]:del z[k]

@cache
def rotation(d,mask,relative=1,swap=False):
    full=(1<<d)-1;half=d//2;sg=(-1)**half
    blocks=[(mask>>(d*i))&full for i in range(4)]
    for j in (1,3):
        m=full
        for i in reversed(range(d)):
            if not blocks[j]>>i&1:continue
            k=(i+half)%d
            sg*=(-1)**((m% (1<<k)).bit_count())*(1 if i<half else -1)
            m^=1<<k
        blocks[j]=m
    v={0:sg}
    for j,block in enumerate(blocks):
        for k in range(d):
            if not block>>k&1:continue
            w={}
            for m,x in v.items():
                for chi in (0,1):
                    h=(2*(chi^int(swap))+j//2)*d+k
                    if m>>h&1:continue
                    c=1 if j%2==0 else relative*(-1)**chi
                    add(w,m|(1<<h),x*c*(-1)**((m>>(h+1)).bit_count()))
            v=w
    return v

def convert(old,d,relative=1,swap=False):
    full=(1<<d)-1;out={}
    for m,z in old.items():
        b=(m&full).bit_count()
        assert all(((m>>(d*i))&full).bit_count()==b for i in range(4))
        mult=Q(4)**(b-d//2)*Q(1,2**d)
        for n,x in rotation(d,m,relative,swap).items():add(out,n,z*x*mult)
    assert all(m.bit_count()==2*d for m in out)
    return out

def five(l,t):
    # The fixed five-dimensional SU(4) basis uses d=2.
    E=[[Q(1),Q(0)],[Q(0),Q(1)]]
    out=[{} for _ in range(3)]
    masks=[(mask,[E[i] for i in range(2) if mask>>i&1]) for mask in (0,1,2,3)]
    for n in range(3):
        for seq in product([item for item in masks if item[0].bit_count()==n],repeat=4):
            vals=T.fivebody(l,t,[v for k,v in seq]);mm=sum(k<<(2*j) for j,(k,v) in enumerate(seq))
            for f,x in zip(out,vals):add(f,mm,x)
    return [convert(f,2) for f in out]

def read(f,rows,d):
    vals=[]
    for row in rows:
        n=len(row);w=np.array(row,dtype=object);v={}
        for t in combinations(range(d),n):
            v[sum(1<<i for i in t)]=T.M.S.N.det(w[:,t]) if n else Q(1)
        vals.append(v)
    return sum(x*prod(v.get((m>>(d*i))% (1<<d),0) for i,v in enumerate(vals)) for m,x in f.items())
