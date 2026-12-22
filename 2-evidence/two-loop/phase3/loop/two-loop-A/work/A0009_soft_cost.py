"""Size of the *unreduced input* for the soft read: no Ward maps or cohomology
are recomputed. Count engineering allocations and diagonal Spin(7) scalar
slots using the curvature modules in B16, before a transposed one-row read.
"""
from collections import Counter
from functools import cache
from itertools import product,combinations,combinations_with_replacement,permutations
from math import prod
import json
from A0006_benchmark import controls
Z=(0,0,0);S=list(product((-1,1),repeat=3));V=[Z]+[tuple(k*int(i==j) for i in range(3)) for j in range(3) for k in (-2,2)]
def weights(t):return Counter(tuple(map(sum,zip(*q))) if q else Z for q in t)
@cache
def ext(n):
    return weights(combinations(S,n)) if 0<=n<=8 else Counter()
def tensor(a,b):
    out=Counter()
    for (x,y,z),u in a.items():
        for (i,j,k),v in b.items():out[x+i,y+j,z+k]+=u*v
    return out
@cache
def leg(kind,t):
    if t<2:return Counter() # The lowest curvature is the one-derivative four-form.
    if kind=='extra':F=tensor(Counter(V),ext(t-2))+ext(t);top=4
    elif kind=='mid':F=ext(t+2).copy();top=2
    else:F=ext(t).copy();top=2
    d=top-t;Q=Counter()
    if d>=0:
        if kind=='small':Q=[Counter(V),Counter(S),Counter({Z:1})][d]
        elif d==0:Q=weights(combinations_with_replacement(V,2))
        elif d==1:Q=tensor(Counter(V),Counter(S))
        elif d==2:Q=ext(2)+(Counter(V) if kind=='extra' else Counter())
        elif d==3:Q=Counter(S)
    F.subtract(Q);assert min(F.values(),default=0)>=0
    return +F
@cache
def left(i,j):return tensor(leg('extra',i),leg('mid',j))
@cache
def right(i,j):return tensor(tensor(leg('small',i),leg('small',j)),Counter(S))
def sign(p):return (-1)**sum(i>j for i,j in combinations(p,2))
def scalar(A,B):
    ans=0;rho=(5,3,1)
    for p in permutations(range(3)):
        for g in product((-1,1),repeat=3):
            a,b,c=[rho[i]-g[i]*rho[p[i]] for i in range(3)]
            ans+=sign(p)*prod(g)*sum(v*B.get((a-i,b-j,c-k),0) for (i,j,k),v in A.items())
    return ans
def main():
    controls();out=[]
    for a,b,c in product(range(11),range(7),range(9)):
        d=19-a-b-c
        if d<0 or d>8:continue
        L=left(a,b);R=right(c,d)
        if not L or not R:continue
        n=scalar(L,R);assert n>=0
        if n:
            t=[a,b,c,d];orders=[x//2 for x in t]
            out.append(dict(t=t,momentum_orders=orders,soft_fermions=sum(x%2 for x in t),
               weight_slots=n,ray_box=prod(1+j for j in orders)))
    dat={}
    for f in (1,3):
        a=[row for row in out if row['soft_fermions']==f]
        dat[str(f)]=dict(allocations=len(a),singlet_slots=sum(row['weight_slots'] for row in a),
              min_ray_box=min(row['ray_box'] for row in a),max_ray_box=max(row['ray_box'] for row in a))
    print(json.dumps(dict(statistics=dat,allocations=out),indent=2))
if __name__=='__main__':main()
