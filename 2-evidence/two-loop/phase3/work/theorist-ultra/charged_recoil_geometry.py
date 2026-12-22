"""Charged-only recoil, retaining the complete strict Killing neutral Fourier superposition."""
from itertools import product
from functools import lru_cache
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import json,numpy as np
from clebsch_fourier_margin import frames
from neutral_pair_space import hc

@lru_cache(None)
def margins(m,n):
    return np.array([a+b for a in product(*(range(i+1) for i in m)) for b in product(*(range(i+1) for i in n))
                     if 0<sum(a)<8 and sum(a)==sum(b)],np.int64)
def bad(frame,m,n):
    v=np.asarray(frame);T=np.array(m+n)@v;ss=margins(m,n)@v
    if not np.any(T):return len(ss),T,ss
    h=next(i for i,x in enumerate(T) if x)
    ok=(ss*T[h]==ss[:,h,None]*T[None,:]).all(axis=1)
    return int(ok.sum()),T,ss
def main():
    d=json.loads((hc.HERE/'clebsch-fourier-214-detector.json').read_text())
    bb=[];good=0;worst=0;sing=Counter(); seen=set()
    for i,(g,j) in enumerate(d['support']):
        m,n=map(tuple,d['margins'][g]);v=d['frames'][str(j)]
        k,T,ss=bad(v,m,n);worst=max(worst,k);sing[k]+=1
        if k:bb.append((i,g,j,k))
        else:good+=1
    print("regular charged-only configurations",good,"of",len(d['support']),"bad subset-margin counts with multiplicities",sorted(sing.items()),flush=True)
    print("first bad rows",bb[:7],flush=True)
if __name__=="__main__":main()

