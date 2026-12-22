"""One row of the equivariant Moore--Penrose inverse of the algebraic torsion.

The row is valid on arbitrary off-shell right sides. All calculations take
place in a finite Cartan weight with exact rational coefficients. The sparse
Krylov implementation need only visit the component reached by the chosen
source monomial. Its target inner product is the induced compact norm.
"""
from functools import lru_cache
from itertools import combinations
from flint import fmpq
from torsion_section import quad,norm
from sparse_torsion import column,fq
from collections import Counter

@lru_cache(maxsize=262144)
def metric_weight(A,S):return fq(norm(A,S))

@lru_cache(maxsize=262144)
def adjoint_column(A,S):
    result=[];N=metric_weight(A,S);byspin=Counter(S)
    for i,j in set(combinations(S,2)):
        rest=list(S);rest.remove(i);rest.remove(j);T=tuple(rest)
        for a,g in axes_for_pair(i,j):
            if a in A:continue
            B=tuple(sorted(A+(a,)))
            v=(-1)**B.index(a)*g*N/metric_weight(B,T)
            result.append(((B,T),v))
    return tuple(result)

@lru_cache(None)
def axes_for_pair(i,j):
    return tuple((a,fq(z)) for a in range(11) if (z:=quad((a,)).get((i,j))))

@lru_cache(maxsize=65536)
def gram_column(A,S):
    C=Counter()
    for (B,T),w in column(A,S):
        for k,q in adjoint_column(B,T):C[k]+=w*q
    return tuple((k,v) for k,v in C.items() if v)

def apply_gram(x):
    out=Counter()
    for k,c in x.items():
        for j,v in gram_column(*k):out[j]+=v*c
    return {k:v for k,v in out.items() if v}

def axpy(x,a,y):
    z=x.copy()
    for k,v in y.items():
        c=z.get(k,0)+a*v
        if c:z[k]=c
        elif k in z:del z[k]
    return z

def inner(x,y):
    if len(x)>len(y):x,y=y,x
    return sum((a*y[k]*metric_weight(*k) for k,a in x.items() if k in y),fmpq(0))

def tau(x):
    z=Counter()
    for k,c in x.items():
        for j,v in column(*k):z[j]+=v*c
    return {k:v for k,v in z.items() if v}

@lru_cache(maxsize=256)
def dual(A,S):
    # In the target solve D D* z = D N^-1 e by conjugate gradients on im D.
    # Store every target vector z as D x. Then <D p,D A p>_M = <A p,A p>_N.
    v={(A,S):1/metric_weight(A,S)}
    x={};r=v;p=v;Ar=apply_gram(r);Ap=Ar;rs=inner(r,Ar)
    it=0
    while rs:
        alpha=rs/inner(Ap,Ap)
        x=axpy(x,alpha,p);r=axpy(r,-alpha,Ap)
        Ar=apply_gram(r);nrs=inner(r,Ar)
        if nrs<0:raise ArithmeticError('nonpositive compact Gram')
        beta=nrs/rs
        p=axpy(r,beta,p);Ap=axpy(Ar,beta,Ap)
        rs=nrs;it+=1
    if tau(r):raise ArithmeticError('inexact functional')
    z=tau(x)
    return {k:c*metric_weight(*k) for k,c in z.items()},it

if __name__=='__main__':
    import json,sys
    obj=json.load(open(sys.argv[1]));A,S=obj['read']
    values,n=dual(tuple(A),tuple(S))
    print(json.dumps(dict(weights=len(values),steps=n)))
