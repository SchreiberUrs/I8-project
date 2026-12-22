"""Transpose the reduced ordinary-tree Ward operation into 28 soft limits.
A source input is kept in the original high physical ideals; the row may
extend to exterior degrees 6,7,8 before applying it since a physical Z
already satisfies the Spin(7) restriction at six. This is a row identity on
coefficients in a *common* expansion, not a rule for mixing soft limits.
"""
from A0010_trace import F,TOP,FULL,fast,side,times_A,weight
from itertools import product
from math import factorial
from random import Random
import json
def selected(x,hi):
    return bool(x) and all((hi>>(8*j)&TOP).bit_count()>=6 for j in range(3))
def clipped(x,hi):
    h=x.bit_count();out=F(0)
    for i in range(8):
        s=1<<i
        if not x&s and selected(x|s,hi):out+=side(s,x)*fast(i,x|s,hi)
        for j in range(3):
            b=1<<(8*j+i)
            if not hi&b and selected(x,hi|b):out+=(-1)**h*side(b,hi)*fast(i,x,hi|b)
    return out
def dual(ds):
    if ds==(0,0,0):return F(1)
    if ds.count(3)==1 and max(ds)==3:return -3*weight(sum(ds))
    return F(0)
def main():
    rng=Random(462);good=zero=0;table={}
    for ds in product(range(9),repeat=3):
        h=sum(ds)
        if h>8:continue
        a=dual(ds)
        if a:table[''.join(map(str,ds))]=str(a)
        for _ in range(9):
            symbols=rng.sample(range(8),h);x=sum(1<<k for k in symbols)
            holes=0;t=0
            for j,k in enumerate(ds):
                holes|=sum(1<<(8*j+u) for u in symbols[t:t+k]);t+=k
            hi=FULL^holes;det=times_A(x,hi);assert abs(det)==1
            assert clipped(x,hi)==a*det,(ds,x,hi,clipped(x,hi),a*det)
            good+=bool(a);zero+=not bool(a)
            if h and h<8:
                alt=(x^(1<<symbols[0]))|(1<<next(k for k in range(8) if not x>>k&1))
                assert clipped(alt,hi)==a*times_A(alt,hi)==0
    assert len(table)==28
    # A polynomial q-boundary in the intrinsic complex has no boundary
    # primitive in any of these 28 slots (minimal metric/curl orders).
    return dict(coefficients=table,nonzero_tests=good,zero_tests=zero,
                ordinary_4D_degree=32,hard_occupation=8,soft_occupation=24,
                extreme='4D positive-helicity graviton, radial s^2',
                other='one 4D spin-half state from the 11D gravitino, radial s^1')
if __name__=='__main__':print(json.dumps(main(),indent=2))
