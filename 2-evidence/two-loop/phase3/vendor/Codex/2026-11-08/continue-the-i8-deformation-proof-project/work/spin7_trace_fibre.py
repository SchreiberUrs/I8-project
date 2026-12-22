"""Spin7-invariant residual waves and a geometric Spin8 broken generator in a null label frame."""
from collections import defaultdict
from functools import cache
from itertools import combinations
from math import comb
from pathlib import Path
import json,numpy as np
from five_plane_cut import wedge
from forward_clifford import T
root=Path(__file__).resolve().parent
def add(z,k,v):
    z[k]=z.get(k,0)+v
    if not z[k]:del z[k]
def summed(parts):
    z={}
    for a,w in parts:
        for k,v in w.items():add(z,k,a*v)
    return z
def pwr(f,n):
    z={0:1}
    for _ in range(n):z=wedge(z,f)
    return z
forms=[{(1<<i)|(1<<j):int(g[i,j]) for i,j in combinations(range(8),2) if g[i,j]} for g in T[1:]]
phi=summed((1,wedge(v,v)) for v in forms)
v8={255:1}
metric={(1<<i)|(1<<(i+8)):1 for i in range(8)}
def polar(f):
    k=next(iter(f)).bit_count();out=[{} for _ in range(k+1)]
    for mask,z in f.items():
        ids=[i for i in range(8) if mask>>i&1]
        for old in range(1<<k):
            listed=[t+8*((old>>j)&1) for j,t in enumerate(ids)]
            sg=(-1)**sum(i>j for a,i in enumerate(listed) for j in listed[a+1:])
            add(out[old.bit_count()],sum(1<<i for i in listed),sg*z)
    return out
pp=polar(phi)
det4=summed(((-1)**j*(12//comb(4,j)),wedge(pp[j],pp[4-j])) for j in range(5))
@cache
def basis(a,b,copy):
    if a==b:
        return [det4 if copy==1 else pwr(metric,b)]
    f=phi if a-b==4 else v8
    return [wedge(pwr(metric,b),u) for u in polar(f)]
def remove(mask,k):
    if mask>>k&1:return mask^(1<<k),(-1)**((mask% (1<<k)).bit_count())
def broken(v):
    z={}
    for mask,u in v.items():
        for a,b in zip(*np.nonzero(T[1])):
            a,b=int(a),int(b)+8;c=int(T[1,a,b-8])
            for dst,w in wedge({(1<<a)|(1<<b):c},{mask:u}).items():add(z,dst,w)
            t=remove(mask,a)
            if t:
                w=remove(t[0],b)
                if w:add(z,w[0],c*u*t[1]*w[1])
    return z
def main():
    rows=json.loads((root/'spin7-flag-contacts.json').read_text())
    bs=[]
    for r in rows:
        a,b=r['a'],r['b']
        for h in range(r['geometric_multiplicity']):
            for j,v in enumerate(basis(a,b,h)):bs.append((a,b,h,j,v))
    from four_flag_trace_certificate import det
    ds=[broken(v) for *_,v in bs]
    from soft_vector_ker import rank_int
    rk=rank_int(ds);assert rank_int(v for *_,v in bs)==len(bs)
    # Full wedge/contraction on the seven-vector orbit is determined by one generator on Spin7 scalars.
    print('Spin7 scalar fibre',len(bs),'broken-generator rank',rk,'Spin8 invariants',len(bs)-rk,flush=True)
    (root/'spin7-trace-fibre.json').write_text(json.dumps(dict(source=len(bs),rank=rk,kernel=len(bs)-rk,labels=[x[:-1] for x in bs]),indent=1))
if __name__=='__main__':main()
