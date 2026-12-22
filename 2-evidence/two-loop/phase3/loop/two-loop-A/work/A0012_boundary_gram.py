"""Column-summed exact ambient boundary Gram for seven three-forms and two spinors.
Real fixed ordered spin-scalar blocks; density has 19 labeled derivatives.
A local SUSY ghost at the first spin slot produces its free gauge wave.
"""
from itertools import permutations,combinations
from functools import cache
from math import factorial
from random import Random
from time import perf_counter
import json
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def det(A):
    (a,b,c),(d,e,f),(g,h,i)=A
    return a*(e*i-f*h)+b*(f*g-d*i)+c*(d*h-e*g)
def trans(A):return tuple(zip(*A))
def plus(A,B):return tuple(tuple(x+y for x,y in zip(u,v)) for u,v in zip(A,B))
def outer(x,y):return tuple(tuple(a*b for b in y) for a in x)
def minor(M,I,J):
    a,b,c=I
    x,y,z=J
    u,v,w=M[a],M[b],M[c]
    return u[x]*(v[y]*w[z]-v[z]*w[y])+u[y]*(v[z]*w[x]-v[x]*w[z])+u[z]*(v[x]*w[y]-v[y]*w[x])
def fixtures(seed,n=7):
    rng=Random(seed);H=[];forms=[]
    for i in range(n):
        pair=rng.sample(range(5),2)
        h=tuple(rng.choice((-2,-1,1,2)) if j in pair else 0 for j in range(5))
        H.append(h);forms.append(tuple(j for j in range(5) if j not in pair))
    total=tuple(-sum(v) for v in zip(*H));a=(0,0,*total[2:]);b=(*total[:2],0,0,0)
    other=(1+(seed%3),1,0,0,0)
    if not any(a) or not any(b):return fixtures(seed+1003,n)
    assert all(all(not H[i][j] for j in forms[i]) for i in range(n))
    # h_a and x_a annihilate spinor e12; h_b and x_b annihilate e345.
    # The first vector-spinor is exactly the local supersymmetry gauge mode h_a e12.
    return H+[a,b],forms,[a,other]
def ordered(U,V,perm,swap,slow=False):
    h,I,x=U;k,J,y=V;n=len(I);a,b=(1,0) if swap else (0,1)
    idx=(*perm,n+a,n+b)
    M=tuple(tuple(sum(r[i]*k[t][j] for r,t in zip(h,idx)) for j in range(5)) for i in range(5))
    v,w=outer(x[0],y[a]),outer(x[1],y[b])
    ms=(M,plus(M,v),plus(M,w),plus(plus(M,v),w))
    # Rank-one changes make every determinant linear in each direction individually.
    c0=c1=c2=0;one=1
    for i,t in enumerate(perm):
        z,zv,zw,zvw=(minor(A,I[i],J[t]) for A in ms)
        dx,dy=zv-z,zw-z
        c2=c2*z+c0*dy+c1*dx+one*(zvw-zv-zw+z)
        c0,c1,one=c0*z+one*dx,c1*z+one*dy,one*z
    if slow:
        # Antisymmetrize the ordered slots in the second copy explicitly.
        # Choose which two form indices contract to the spinor vectors and
        # sum the remaining explicit derivative-label assignments independently.
        from itertools import product
        tot=0
        for per in product(list(permutations(range(3))),repeat=n):
            vi=[q for i in range(n) for q in I[i]];wj=[J[t][j] for i,t in enumerate(perm) for j in per[i]]
            sign=(-1)**sum(r[u]>r[v] for r in per for u in range(3) for v in range(u+1,3))
            for u,z in permutations(range(3*n),2):
                p=sign*x[0][vi[u]]*y[a][wj[u]]*x[1][vi[z]]*y[b][wj[z]]
                for l,(t,g) in enumerate(zip(vi,wj)):
                    if l not in (u,z):p*=sum(h[i][t]*k[j][g] for i,j in enumerate(idx))
                tot+=p
        assert tot==c2
    return c2
def gram(U,V):
    n=len(U[1]);return sum(ordered(U,V,perm,s) for perm in permutations(range(n)) for s in (0,1))*factorial(3*n-2)
def main():
    t=perf_counter()
    controls=[]
    for i in range(10):
        rng=Random(899+i)
        def test():
            r=lambda:tuple(rng.randrange(-2,3) for _ in range(5))
            return [r() for _ in range(4)],[tuple(sorted(rng.sample(range(5),3))) for _ in range(2)],[r(),r()]
        u,v=test(),test()
        for p in permutations(range(2)):
            for s in (0,1):controls.append(ordered(u,v,p,s,True))
    # Small fixtures need not span five; every formula also holds there.
    vals=[]
    us=[fixtures(i) for i in (85,114,153)]
    for n,u in enumerate(us):
        for j,v in enumerate(us[:n+1]):
            st=perf_counter();g=gram(u,v);vals.append((n,j,str(g),perf_counter()-st))
    G=[[int(next(r[2] for r in vals if r[:2]==(max(a,b),min(a,b)))) for b in range(3)] for a in range(3)]
    assert all(G[j][j]>=0 for j in range(3))
    print(json.dumps(dict(seeds=[85,114,153],matrix=[[str(q) for q in row] for row in G],determinant=str(det(G)),
         signed_spin_block='charge conjugation B(e12,e345) normalized to 1; Koszul exchange cancels its antisymmetry',
         normalization='one common contraction description per metric pairing and 19 derivative-slot assignments, integral 3-form determinant units, sum over simultaneous-order-relative permutations',
         controls=len(controls),nonzero_controls=sum(bool(v) for v in controls),per_entry_seconds=[r[-1] for r in vals],time=perf_counter()-t),indent=2))
if __name__=='__main__':main()

