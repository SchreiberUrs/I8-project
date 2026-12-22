"""One 5D R-flavour: Pfaffian syzygy and all components of factorization, over Z."""
import numpy as np
from itertools import combinations, permutations
from collections import Counter
def eps(t):return (-1)**sum(x>y for i,x in enumerate(t) for y in t[i+1:])
def wedge(A,B):
    out=Counter()
    for a,x in A.items():
        for b,y in B.items():
            if a&b:continue
            s=sum((a>>(i+1)).bit_count() for i in range(b.bit_length()) if b>>i&1)
            out[a|b]+=(-1)**s*x*y
    return {a:x for a,x in out.items() if x}
def wedgeforms(M):
    u={0:1}
    for row in M:u=wedge(u,{1<<i:int(x) for i,x in enumerate(row) if x})
    return u
J=np.kron(np.eye(3,dtype=int),np.array([[0,1],[-1,0]]))
def numerator(L):
    p=L@J@L.T
    dual=np.zeros((4,4),dtype=int)
    for a,b,c,d in permutations(range(4)):
        dual[a,b]+=eps((a,b,c,d))*p[c,d]
    dual//=2
    mass=p[0,1]*p[2,3]-p[0,2]*p[1,3]+p[0,3]*p[1,2]
    assert np.array_equal(p@dual,-mass*np.eye(4,dtype=int))
    U=L.T@dual@L-mass*J
    assert not np.any(L@J@U)
    # all Pluecker quadrics: auxiliaries carry a single determinant^2 flavour weight
    for a,b,c,d in combinations(range(6),4):
        assert U[a,b]*U[c,d]-U[a,c]*U[b,d]+U[a,d]*U[b,c]==0
    return int(mass),{(1<<a)|(1<<b):int(U[a,b]) for a,b in combinations(range(6),2) if U[a,b]}
def leg(t,k):return np.array([[1,0],[0,k],[t,0],[0,t*k]],dtype=int)
left=np.column_stack([leg(0,-1),leg(1,3),leg(2,-3)])
K=leg(3,1); right=-left
assert not np.any(left@J@left.T+K@J[:2,:2]@K.T)
M=np.zeros((4,14),dtype=int);M[:,:6]=left;M[:,12:]=K
N=np.zeros((4,14),dtype=int);N[:,6:12]=right;N[:,12:]=-K
a=wedge(wedgeforms(M),wedgeforms(N))
actual={k-(3<<12):v for k,v in a.items() if k>>(12)==3}
m,U=numerator(left);assert m==0 and U
pred=wedge(wedgeforms(np.column_stack([left,right])),U)
assert actual=={k:-v for k,v in pred.items()}
for seed in range(7):
    rng=np.random.default_rng(seed)
    M=rng.integers(-3,4,(4,6))
    m,u=numerator(M)
print('Pfaffian closure and decomposability checked. All',len(actual),'nonzero one-flavour sewn coefficients matched with fixed sign.')
