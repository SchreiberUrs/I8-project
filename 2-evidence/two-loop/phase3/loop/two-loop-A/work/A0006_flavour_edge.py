"""Bott reduction on the scalar-normal flavour projective space P^3.
Decompose d_x first on a fixed transverse-vector degree b.
"""
from A0006_physical_counts import spin,vec,powers,zero,one,ALT,R,xyz,sign
from A0006_benchmark import controls
from functools import cache
from itertools import permutations
from collections import Counter
from math import prod
import json

def parts(n,cap,rows,p=()):
    if not n:yield p;return
    if not rows:return
    for j in range(min(n,cap),0,-1):yield from parts(n-j,j,rows-1,p+(j,))
def trans(q):return tuple(sum(v>i for v in q) for i in range(q[0])) if q else ()
def lr(k,mu,lam=(3,3,2,2)):
    k=k+(0,)*(4-len(k));mu=mu+(0,)*(4-len(mu))
    if any(a>b for a,b in zip(k,lam)) or sum(k)+sum(mu)!=sum(lam):return 0
    cells=[(i,j) for i in range(4) for j in reversed(range(k[i],lam[i]))]
    vals={};counts=[0]*4
    def step(n):
        if n==len(cells):return 1
        i,j=cells[n];out=0
        for u in range(4):
            if counts[u]>=mu[u] or (u and counts[u]>=counts[u-1]):continue
            if vals.get((i-1,j),-1)>=u or vals.get((i,j+1),4)<u:continue
            vals[i,j]=u;counts[u]+=1;out+=step(n+1);counts[u]-=1;del vals[i,j]
        return out
    return step(0)

@cache
def sym(k,j):
    return powers(spin if k=='S' else vec,1 if k=='S' else 2,j,False)[j]
@cache
def schur(k,q):
    if not q:return one
    s=len(q);out=zero
    # Evaluate the banded Jacobi-Trudi determinant recursively, discarding
    # impossible columns immediately. Inputs occurring here are small.
    def walk(i,used,c,term):
        nonlocal out
        if i==s:out+=term*c;return
        for j in range(s):
            d=q[i]-i+j
            if used>>j&1 or d<0:continue
            walk(i+1,used|1<<j,c*(-1)**((used>>(j+1)).bit_count()),term*sym(k,d))
    walk(0,0,1,one)
    return out
@cache
def spin_inv(mu,s):
    V=schur('V',mu);S=schur('S',s);shift=10+2*sum(mu)+sum(s)
    return int((V*S*ALT).to_dict().get((shift,)*3,0))
def bott(b,nu):
    v=nu+(0,)*(3-len(nu))
    A=(5-b,2-v[2],1-v[1],-v[0])
    if len(set(A))<4:return None
    q=sum(x<y for j,x in enumerate(A) for y in A[j+1:])
    wt=tuple(-(x-y) for x,y in reversed(tuple(zip(sorted(A,reverse=True),(3,2,1,0)))))
    return q,wt
def main():
    out={};special={}
    for b in range(7):
        controls();r=12-2*b;classes=[]
        for nu in parts(r,8,3):
            ans=bott(b,nu)
            if ans is None:continue
            q,k=ans
            # Only the degrees relevant for incoming/outgoing maps through g=1.
            if (q,b) not in [(0,3),(1,4),(2,5)]:
                classes.append([list(nu),q,list(k)]);continue
            assert min(k)>=0
            for mu in parts(b,b,4):
                l=lr(k,mu)
                if not l:continue
                m=spin_inv(mu,trans(nu))
                if m:special.setdefault((q,b),[]).append([list(nu),list(mu),list(k),l,m,l*m])
            classes.append([list(nu),q,list(k)])
        out[b]=classes
    assert all(q!=1 or b==4 for b,rr in out.items() for _,q,_ in rr)
    data={f'g{g}_b{b}':v for (g,b),v in special.items()}
    print(json.dumps(dict(all_bott=out,special=data,edge_sizes={k:sum(i[-1] for i in v) for k,v in data.items()}),indent=2))
if __name__=='__main__':main()

