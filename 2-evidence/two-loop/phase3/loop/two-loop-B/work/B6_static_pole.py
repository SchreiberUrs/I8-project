"""Independent component check of the parity-completed sextic GX exchange."""
from B6_gx_pole import determinant_rows,star,AB,F,P,mass
from itertools import combinations,product
from math import prod
import numpy as np
def audit(G,ref):
    L,R=G[:4],G[4:]
    inp=np.array([[(7*f+3)*(k+2)**2+(-1)**k*(f+2)**2 for k in range(6)] for f in range(4)],dtype=np.int64)
    masks=[(1<<a)|(1<<b) for a,b in AB];total=0
    for q in product(range(6),repeat=4):
        k=sum(masks[i]<<(4*f) for f,i in enumerate(q));total+=ref[k]*prod(int(inp[f,i]) for f,i in enumerate(q))
    val=0
    for a,b in combinations(range(1,6),2):
        A=(0,a,b);B=tuple(x for x in range(6) if x not in A)
        z=[[mass(L[:,2*i:2*i+2],L[:,2*j:2*j+2]) for i,j in combinations(S,2)] for S in (A,B)]
        m=sum(z[0]);assert m==sum(z[1])
        src=sum(2*prod(q)-m*sum(x*y for x,y in combinations(q,2)) for q in z)
        w=0
        for S in (A,B):
            v=determinant_rows(L,R,S)
            for t in (v,star(v)):w+=prod(int(x) for x in (inp@t[0])%P)
        val=(val-F.red(src/(4*m))*w)%P
    assert val==F.red(total),(val,F.red(total))
    return val
