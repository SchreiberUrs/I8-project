"""Writer-of-Q check of the load-minor corollary at two loops (20 Dec 2026).
D_Z = det[Z_a (x) H_aj] lies in d5(H)^2 (generalized Laplace) and vanishes to order 2 about a 4-plane."""
import itertools, random
import sympy as sp
import sympy.combinatorics
random.seed(11)
Z=[(1,0),(0,1),(-1,-1)]
def DZ(H,paths):
    return sp.Matrix([[Z[a][c]*h for c in range(2) for h in H[j]] for j,a in enumerate(paths)]).det()
def laplace(H,paths):
    n=len(H); tot=0
    for S in itertools.combinations(range(n),5):
        Sc=[j for j in range(n) if j not in S]
        sgn=sp.combinatorics.Permutation(list(S)+Sc).signature()
        c=1
        for j in S: c*=Z[paths[j]][0]
        for j in Sc: c*=Z[paths[j]][1]
        tot+=sgn*c*sp.Matrix([H[j] for j in S]).det()*sp.Matrix([H[j] for j in Sc]).det()
    return tot
for paths in ([0]*4+[1]*3+[2]*3,[0]*5+[1]*5,[0]*2+[1]*4+[2]*4,[0]*1+[1]*4+[2]*5):
    H=[[random.randint(-5,5) for _ in range(5)] for _ in range(10)]
    assert DZ(H,paths)==laplace(H,paths)
eps=sp.symbols('eps'); paths=[0]*4+[1]*3+[2]*3
basis=[[random.randint(-4,4) for _ in range(5)] for _ in range(4)]
H=[]
for j in range(10):
    cf=[random.randint(-3,3) for _ in range(4)]
    v0=[sum(cf[k]*basis[k][i] for k in range(4)) for i in range(5)]
    H.append([v0[i]+eps*random.randint(-3,3) for i in range(5)])
low=min(m[0] for m in sp.Poly(sp.expand(DZ(H,paths)),eps).monoms())
assert low>=2
print("load-minor checks pass; lowest order about a four-plane:",low)
