"""Planar saturated three-chain contraction, retaining the angular covariance.

The 33 exterior bits order the 15 Plucker differentials then nine normal
D's from each loop. The paths are kept separate until their complements
are sewn on the middle edge. All wedge arithmetic uses signed integers.
"""
from collections import defaultdict
from functools import lru_cache
from itertools import product
from math import comb
from E0005_symbols import AX,DBITS,RCOUNT,SIG,Frame,cross,signmask,wedge

RM=(1<<RCOUNT)-1
FULL=(1<<(RCOUNT+2*DBITS))-1


def expand_shared(poly):
    out=defaultdict(int)
    for m,val in poly.items():
        ds=[i for i in range(DBITS) if m>>(RCOUNT+i)&1]
        for slots in product(range(2),repeat=len(ds)):
            mask=m&RM; sign=1
            for i,k in zip(ds,slots):
                bit=1<<(RCOUNT+DBITS*k+i)
                sign*=cross(mask,bit)
                mask|=bit
            out[mask]+=sign*val
    return {m:v for m,v in out.items() if v}


def middle(A,B,single):
    if not A or not B or not single: return 0
    right={(b&RM)|((b&~RM)<<DBITS):v for b,v in B.items()}
    total=0
    for a,x in A.items():
        sa=signmask(a)
        for c,z in single.items():
            if a&c: continue
            b=FULL^(a|c)
            y=right.get(b)
            if y:
                sign=((sa&b).bit_count()+(signmask(a|b)&c).bit_count())&1
                total+= -x*y*z if sign else x*y*z
    return total


def dd_only(frame):
    shared=expand_shared(frame.b1)
    pref=[wedge(frame.b1,frame.rprod(i,4-i)) for i in range(5)]
    trace=[];witness=None
    for k in AX:
        cur=frame.cliff_DD_DD(k)
        left=[wedge(cur,pref[i]) for i in range(5)]
        entries=[middle(left[4-j],left[j],shared) for j in range(3)]
        value=sum((-1)**j*comb(2,j)*x for j,x in enumerate(entries))
        trace.append(SIG[k]*value)
        if witness is None and any(entries):
            witness=dict(axis=k,inner_placement_entries=entries,grouped=value)
    return dict(sector="7 b1DD, 8 R1",covariance_11=0,covariance_22=0,
                covariance_12_by_diagonal_axis=trace,covariance_12=sum(trace),
                inner_placement_witness=witness)


if __name__=="__main__":
    import json
    print(json.dumps(dd_only(Frame()),indent=2))
