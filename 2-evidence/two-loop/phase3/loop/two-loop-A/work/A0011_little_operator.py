"""Transport opposite chiral SL2 rotations to 5D unit exterior tests.
Check the one-leg operator against the independent joint two-leg transform."""
from A0011_normal_coordinates import CH,W,Q,controls,digest
from fractions import Fraction
from collections import Counter
from functools import cache
from random import Random
from pathlib import Path
from itertools import product
import json
GEN=[((0,1),(0,0)),((0,0),(1,0)),((1,0),(0,-1))]
def sparse(c):return {k:v for k,v in c.items() if v}
@cache
def rotate(d,m):
    ns=[((m>>(f*d))&((1<<d)-1)).bit_count() for f in range(4)]
    N=2*d+ns[0]+ns[2]-ns[1]-ns[3]
    return {k:Q(v,2**(N//2)) for k,v in CH.rotation(d,m).items()}
def spin(d,m,leg,K,sg):
    a=Counter();w=d//2
    for f in range(4):
        for i in (0,1):
            ix=d*f+i*w+leg;bi=1<<ix
            if not (m&bi):continue
            for j in (0,1):
                c=K[i][j]
                if not c:continue
                iy=d*f+j*w+leg;bj=1<<iy;n=m^bi
                if n&bj:continue
                c*=(-1)**((n%bi).bit_count()+(n%bj).bit_count())
                a[n^bj]+=c*(1 if f<2 else sg)
    return sparse(a)
@cache
def op(m,K,sg=-1):
    new=Counter()
    for n,c in rotate(2,m).items():
        for k,v in spin(2,n,0,K,sg).items():new[k]+=c*v
    ret={}
    for k in range(m.bit_count()%2,256):
        if k.bit_count()%2!=m.bit_count()%2:continue
        q=sum(v*new.get(n,0) for n,v in rotate(2,k).items())/Q(2**(m.bit_count()%2))
        if q:ret[k]=q
    return ret
def indices(d,leg):return [d*f+(d//2)*i+leg for f in range(4) for i in (0,1)]
def take(d,m,leg):
    pi=indices(d,leg);loc=sum((1<<j) for j,i in enumerate(pi) if m>>i&1)
    rem=m
    for i in pi:rem&=~(1<<i)
    c=(-1)**sum((rem% (1<<i)).bit_count() for i in pi if m>>i&1)
    return loc,rem,c
def insert(d,rem,loc,leg):
    v=rem
    for j,i in enumerate(indices(d,leg)):
        if loc>>j&1:v|=1<<i
    l,r,c=take(d,v,leg);assert l==loc and r==rem
    return v,c
def full(d,m,leg,K,sg):
    a,rem,c=take(d,m,leg);ls={}
    for v,x in op(a,K,sg).items():
        n,b=insert(d,rem,v,leg);ls[n]=x*c*b
    return ls
def main():
    controls();rng=Random(66731);rows=[]
    for g,K in enumerate(GEN):
        for sg in (-1,1):
            for m in [0,85,255,95,*rng.sample(range(1<<16),18)]:
                for k in (0,1):
                    a=Counter();b=Counter()
                    for n,v in full(4,m,k,K,sg).items():
                        for w,c in rotate(4,n).items():a[w]+=v*c
                    for n,v in rotate(4,m).items():
                        for w,c in spin(4,n,k,K,sg).items():b[w]+=v*c
                    assert sparse(a)==sparse(b),(g,sg,m,k,sparse(a),sparse(b))
                    if sg==1:assert full(4,m,k,K,sg)==spin(4,m,k,K,1)
                    rows.append(bool(sparse(a)))
    return dict(joint_two_leg_checks=len(rows),nonzero=sum(rows),one_leg_opposite_generators=[
        {'nonzero':sum(len(op(m,K)) for m in range(256)),'change_in_occupation':sorted({k.bit_count()-m.bit_count() for m in range(256) for k in op(m,K)})}
        for K in GEN],inputs={p.name:digest(p) for p in (Path(__file__),W/'A0011-normal-coordinates.json',Path(CH.__file__))})
if __name__=='__main__':print(json.dumps(main(),indent=1))
