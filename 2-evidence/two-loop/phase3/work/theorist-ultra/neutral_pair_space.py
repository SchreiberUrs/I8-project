"""Degree-(2,2,1,1,1,1) pair determinants and common-line neutral backgrounds of A12."""
from collections import defaultdict,Counter
from fractions import Fraction as Q
from itertools import combinations,combinations_with_replacement,permutations,product
from hashlib import sha256
from math import prod
from functools import lru_cache
from time import monotonic
import numpy as np
import hard_covector as cov
hc=cov.hc
H=tuple(dict.fromkeys(tuple(v[:4]) for v in hc.geom()[:8]))
M=(2,2,1,1,1,1)
DIRECTIONS=[tuple(t for t in range(4) if t!=next(j for j,c in enumerate(h) if c)) for h in H]
unit=lambda j:tuple(int(j==k) for k in range(4))
def determinant(cols):
    return sum((-1)**sum(a>b for k,a in enumerate(o) for b in o[k+1:])*prod(col[j] for col,j in zip(cols,o)) for o in permutations(range(4)))
@lru_cache(maxsize=None)
def power(k):return tuple(combinations_with_replacement(range(3),k))
def monomials(M):return product(*(power(k) for k in M))
basis=tuple(monomials(M));index={b:i for i,b in enumerate(basis)}
def bil(i,j):
    return [(a,b,v) for a,x in enumerate(DIRECTIONS[i]) for b,y in enumerate(DIRECTIONS[j])
            if (v:=determinant((H[i],unit(x),H[j],unit(y))))]
def columns(i,j):
    deg=tuple(m-int(k==i or k==j) for k,m in enumerate(M));B=bil(i,j)
    for word in monomials(deg):
        z={}
        for a,b,c in B:
            w=list(word);w[i]=tuple(sorted(w[i]+(a,)));w[j]=tuple(sorted(w[j]+(b,)))
            z[index[tuple(w)]]=c
        yield z

def reduce_column(col,p,rows):
    z={k:v%p for k,v in col.items() if v%p}
    while z:
        i=min(z);v=z[i]
        if i not in rows:
            u=pow(v,-1,p);rows[i]={k:(a*u)%p for k,a in z.items()};return
        for k,a in rows[i].items():
            b=(z.get(k,0)-v*a)%p
            if b:z[k]=b
            elif k in z:del z[k]
def pair_rank(p):
    rows={};sizes=[]
    for i,j in combinations(range(6),2):
        for x in columns(i,j):reduce_column(x,p,rows)
        sizes.append(len(rows))
    return rows,sizes

def poly_eval(M,dirs,prime):
    # Four times the evaluation of the Bose-polarized monomials. Two repeated slots.
    rows=[]; k=0
    for i,mu in enumerate(M):
        x=dirs[k:k+mu]; k+=mu
        if mu==2:
            a,b=x; rows.append(np.array([(a[u]*b[v]+a[v]*b[u])%prime for u,v in power(mu)],dtype=np.int64))
        else:rows.append(np.array(x[0],dtype=np.int64))
    z=np.array([1],dtype=np.int64)
    for v in rows:z=np.outer(z,v).reshape(-1)%prime
    return z
def coordinates(h,u):
    j=next(j for j,c in enumerate(h) if c);assert h[j]==1
    return tuple(u[i]-u[j]*h[i] for i in range(4) if i!=j)
def eval_rows(fixtures,p):return np.array([poly_eval(M,[coordinates(h,u) for h,u in zip(hs,aa)],p) for _,hs,aa in fixtures])
def common_rank(p):
    # Degree-eight polynomials on the affine chart u_0=1; integer simplex interpolation.
    pts=[(1,a,b,c) for a in range(9) for b in range(9-a) for c in range(9-a-b)]
    z=np.array([poly_eval(M,[coordinates(h,u) for h,mu in zip(H,M) for _ in range(mu)],p) for u in pts])
    return cov.rank(z,p)
def main():
    for path,pin in hc.PINS.items():assert sha256(path.read_bytes()).hexdigest()==pin
    u=hc.archive(hc.FIX,"compact-fixed-reference-tests.json")
    for p in (1009,1013):
        E=eval_rows(u["fixtures"],p);rows,sizes=pair_rank(p)
        print("prime, dimension, pair ideal growth, common-line rank",p,len(basis),sizes,common_rank(p),flush=True)
        ranks=[];D=[]
        for i,j in combinations(range(6),2):
            V=np.column_stack([sum(c*E[:,k] for k,c in z.items())%p for z in columns(i,j)])
            ranks.append(cov.rank(V,p))
            if not D or cov.rank(np.column_stack(D),p)<len(E):D.append(V)
        print("per-pair raw return ranks",ranks,"combined",cov.rank(np.column_stack(D),p),flush=True)
if __name__=="__main__":main()
