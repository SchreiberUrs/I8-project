"""Test the Spin(2) rotation of the seven possible W8 even normal-jet components."""
from itertools import permutations,combinations
from math import prod
import json
from pathlib import Path
root=Path(__file__).resolve().parent
def sg(a,b):
    n=0
    while b:
        x=b&-b;b-=x;n^=(a>>(x.bit_length())).bit_count()&1
    return -1 if n else 1
def add(z,k,x):
    if x:z[k]=z.get(k,0)+x
    if k in z and not z[k]:del z[k]
def wedge(a,b):
    z={}
    for i,u in a.items():
        for j,v in b.items():
            if not i&j:add(z,i|j,sg(i,j)*u*v)
    return z
def mask(i,j):
    if i==j:return 0,0
    return (1<<i)|(1<<j),1 if i<j else -1
def tau(i,j):
    z={}
    for a in range(3):
        for h,k,c in [(a,a+3,1),(a+3,a,-1)]:
            n,s=mask(6*i+h,6*j+k);add(z,n,c*s)
    return z
def omega(i,j):return ((1 if i%2==0 else -1) if j==i^1 else 0)
def family():
    D={};I={};T={(i,j):tau(i,j) for i in range(4) for j in range(4)}
    for p in permutations(range(4)):
        s=(-1)**sum(x>y for i,x in enumerate(p) for y in p[i+1:])
        z={0:s}
        for i,j in enumerate(p):z=wedge(z,T[i,j])
        for k,x in z.items():add(D,k,x)
    for i,j in T:
        a,b=i^1,j^1
        for k,x in wedge(T[i,j],T[a,b]).items():add(I,k,x*omega(i,a)*omega(j,b))
    M=wedge(I,D);full=(1<<24)-1
    def star(z):return {full^k:sg(k,full^k)*x for k,x in z.items()}
    assert D and I and M
    return [{0:1},I,D,M,star(D),star(I),{full:1}]
def broken():
    # In the split 3+3 residual label chart, the label metric is symmetric
    # and its flavour coefficient is the defining alternating form of Sp4.
    g={}
    for r in range(3):
        for i,j in ((0,1),(1,0),(2,3),(3,2)):
            k,s=mask(6*i+r,6*j+r+3);add(g,k,omega(i,j)*s)
    return g
def rows():
    z=family();g=broken();allrows=[]
    for i in range(6):
        up=wedge(g,z[i]);down={}
        for m,v in z[i+1].items():
            for k,c in g.items():
                if m&k==k:add(down,m^k,sg(k,m^k)*v*c)
        keys=sorted(set(up)|set(down))
        # Both maps have convention-independent relative nonzero scales.
        rec=[[up.get(h,0),down.get(h,0)] for h in keys]
        k=next(j for j,rr in enumerate(rec) if rr[0]);ix=[k]
        t=next((j for j,rr in enumerate(rec) if rr[0]*rec[k][1]!=rr[1]*rec[k][0]),None)
        if t is not None:ix.append(t)
        allrows.append(dict(i=i,sizes=[len(up),len(down)],keys=[keys[j] for j in ix],entries=[rec[j] for j in ix],pair_rank=len(ix)))
    return z,allrows
def run():
    z,rec=rows()
    import numpy as np
    import five_quartic_pencil as P
    mat=[];masks=[]
    for r in rec:
        i=r['i']
        for k,(x,y) in zip(r['keys'],r['entries']):
            row=[0]*7;row[i:i+2]=[x,y];mat.append(row);masks.append(k)
    mat=np.array(mat,dtype=object);_,ids=P.rref(mat.T);kernel=P.kernel(mat)
    out=dict(fock_support=list(map(len,z)),pair_rows=rec,rank=len(ids),independent_rows=mat[ids].tolist(),masks=[masks[i] for i in ids],kernel=[[str(x) for x in row] for row in kernel])
    (root/'seven-hidden-jet-rotation.json').write_text(json.dumps(out))
    print('second jet Spin2 rank',len(ids),'of 7, pair ranks',[x['pair_rank'] for x in rec],flush=True)
if __name__=='__main__':run()
