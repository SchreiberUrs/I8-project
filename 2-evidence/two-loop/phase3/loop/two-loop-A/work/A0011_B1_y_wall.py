"""Strict four-plane, longitudinal GX outer wall of the first-higher 3321 B1 source.
Resolve the h=8 norm into three marked graviton complements before comparing chambers."""
from A0011_velocity_source import make,bw,W,read,rays
from A0011_outer_velocity import walls,br,factor as radial
from A0011_outer_toric import expr,factor
from A0011_outer_bound import pure
from A0010_verify_matrix import controls
from A0010_resume import robust
from replay_A0010 import digest
from B6_wall_symbol import words
from B6_normal import do
from fractions import Fraction as Q
from functools import cache
from types import FunctionType
from itertools import combinations
from collections import Counter
from pathlib import Path
import numpy as np,json
@cache
def grav_rows():
    a=np.load(bw/'B6-3321-r1-c5.npy');e={int(k):int(v) for k,v in a};div=1;rows=[]
    for j,n in ((1,6),(2,6),(3,4)):
        d,b=do(e,j,n,'physical');q=Counter({k:v*d for k,v in e.items()});q.subtract(b)
        rows.append(({k:int(v) for k,v in q.items() if v},div*d));e=b;div*=d
    assert not e
    return rows
@cache
def profile(j,spin):
    if spin==3:return words(1,j-2)
    r,den=grav_rows()[j-4]
    if not r:return {}
    a=np.array(sorted(r.items()),np.int64)
    fn=make(words.__wrapped__,[("data=np.load(W/f'B6-3321-r{r}-c{c}.npy')","data=arr")],dict(arr=a))
    return {k:Q(v,den) for k,v in fn(0,0).items()}
def substituted(fn,j,spin):
    return FunctionType(fn.__code__,dict(fn.__globals__,words=lambda r,c:profile(j,spin)),argdefs=fn.__defaults__)
def main():
    controls();files=[Path(__file__),W/'A0011_outer_bound.py',W/'A0011_outer_toric.py',W/'A0011_outer_velocity.py',W/'A0011-wall-audit.json',bw/'B6_wall_symbol.py',bw/'B6_normal.py',*[bw/f'B6-3321-r1-c{c}.npy' for c in (2,3,4,5)]]
    sig={p.name:digest(p) for p in files};fp=W/'A0011-B1-y-outer.json'
    d=read(fp) if fp.exists() else dict(inputs=sig,mixed={},pure={},cross={});assert d['inputs']==sig
    def save():
        tmp=fp.with_suffix('.tmp');tmp.write_text(json.dumps(d,separators=(',',':')));robust(tmp,fp)
    for j in (4,5,6):
        for spin in (3,4):
            w=profile(j,spin);f=FunctionType(factor.__code__,dict(factor.__globals__,expr=substituted(expr,j,spin)),argdefs=factor.__defaults__)
            for A in walls(j):
                controls();key=f'{j}/{spin}/'+''.join(map(str,A))
                if key in d['mixed']:continue
                if w:
                    z=[f(A,j,(2+h,0,0,1),h) for h in (0,1)]
                    if (A,j)==((0,3,6),6):
                        alt=substituted(radial,j,spin)
                        if spin==3:assert z==[alt(A,j,(2+h,0,0,1),h) for h in (0,1)]
                        d['cross'][key]=z
                else:z=['0','0']
                d['mixed'][key]=z;save()
            if w:
                for A in [(0,1,2),*combinations(range(3,7),3)]:
                    if min(A)>=3 and j not in A:continue
                    key=f'{j}/{spin}/'+''.join(map(str,A))
                    if key in d['pure']:continue
                    for sc in [(2,3,5,7),(3,-1,4,6),(3,4,2,-3)]:
                        v=substituted(pure,j,spin)(A,j,sc)
                        if v is not None and v>4:break
                    assert v is not None and v>4,(j,spin,A,v)
                    d['pure'][key]=[v,sc];save()
    S=[sum(Q(v[h]) for v in d['mixed'].values()) for h in (0,1)]
    rs=rays();C=sum(br(q,rs[0])**2*br(q,rs[3]) for q in ((1,0),(0,1),(-1,-1)))
    assert S[0]==-176*C,(S,C)
    d['minimal_and_higher']=list(map(str,S))
    d['by_mark']={j:[str(sum(Q(v[1]) for k,v in d['mixed'].items() if k.startswith(f'{j}/{s}/'))) for s in (3,4)] for j in (4,5,6)};save();print(d['minimal_and_higher'],flush=True)
if __name__=='__main__':main()
