"""Independent Gram-determinant check of the polarization and both exchange tensors."""
from functools import lru_cache
from fractions import Fraction as Q
from math import prod
from itertools import product
import json
import superspace_rank as ext

def determinant(rows):
    n=len(rows)
    if not n:
        return 1
    # Exact Laplace expansion along the sparsest row.
    i=min(range(n),key=lambda i:sum(bool(x) for x in rows[i]))
    return sum((-1)**(i+j)*x*determinant([r[:j]+r[j+1:] for k,r in enumerate(rows) if k!=i])
               for j,x in enumerate(rows[i]) if x)

@lru_cache(None)
def dot(v,w):
    return sum(a*b for a,b in zip(v,w))-2*v[0]*w[0]

@lru_cache(None)
def gram(v,w):
    return determinant([[dot(a,b) for b in w] for a in v])

def state(p,indices):
    # Coframes for the potential are positive orthonormal screen vectors.
    basis=[tuple(p)+(0,)*8]
    if len(indices)==2:
        basis.append((0,Q(p[2],p[0]),-Q(p[1],p[0]))+(0,)*8)
        assert dot(basis[0],basis[1])==0 and dot(basis[1],basis[1])==1
    basis.extend(tuple(int(k==i) for k in range(11)) for i in indices)
    assert dot(basis[0],basis[0])==0
    return tuple(basis)

@lru_cache(None)
def cofactors(v,w):
    ans=[]
    for i,j in product(range(4),repeat=2):
        c=(-1)**(i+j)*gram(v[:i]+v[i+1:],w[:j]+w[j+1:])
        if c:
            ans.append((v[i],w[j],c))
    return ans

def triple(a,b,c,d):
    scalar=gram(a,b)*gram(c,d)
    # (M+M^t-g ab):(N+N^t-g cd) - tr(T)tr(S)/9.
    stress=-6*scalar
    for x,y,k in cofactors(a,b):
        for u,v,h in cofactors(c,d):
            stress+=2*k*h*(dot(x,u)*dot(y,v)+dot(x,v)*dot(y,u))
    return scalar,stress,gram(a+b,c+d)

def check(a,b,r):
    ps=[(r,r,0),(r,-r,0),(-r,-a,-b),(-r,a,b)]
    mask_count=0
    for sets,m in ext.orbits():
        v=[state(p,idx) for p,idx in zip(ps,sets)]
        w=[ext.field(p,idx) for p,idx in zip(ps,sets)]
        for i,j,k,l in ext.PAIRS:
            actual=triple(v[i],v[j],v[k],v[l])
            expect=ext.contractions(ext.pair(w[i],w[j]),ext.pair(w[k],w[l]))
            assert actual==expect
            mask_count+=1
    return mask_count

if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    checks=sum(check(*x) for x in ((3,4,5),(5,12,13)))
    assert checks==540
    print(json.dumps(dict(channel_triples=checks,exact_component_comparisons=3*checks)))
