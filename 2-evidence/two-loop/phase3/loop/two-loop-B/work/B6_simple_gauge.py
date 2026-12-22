"""Symplectic reduction on four isotropic pivot columns and two intact little pairs."""
from B6_exact_pull import J,cut,np,fmpq
from itertools import combinations,product
from contextlib import contextmanager
from functools import cache
from math import lcm
from time import perf_counter

def determinants(a):
    # Four columns from different little blocks form an isotropic subspace.
    vals=[]
    for blocks in combinations(range(6),4):
        for sides in product(range(2),repeat=4):
            p=tuple(2*k+b for k,b in zip(blocks,sides))
            from flint import fmpq_mat
            d=fmpq_mat([[a[i][j] for j in p] for i in range(4)]).det()
            if d:vals.append((p,d))
    return vals
def eliminate(m):
    n=len(m);a=np.column_stack((m,np.eye(n,dtype=int))).astype(object)
    for j in range(n):
        r=next(i for i in range(j,n) if J.h(a[i,j]))
        if r!=j:a[[r,j]]=a[[j,r]]
        a[j]=a[j]*J.const(a[j,j]).inv()
        for i in range(n):
            if i!=j and a[i,j]:a[i]-=a[j]*a[i,j]
    return a[:,n:]
def dar(L,O):
    h=[[fmpq(J.h(v)) for v in line] for line in L]
    opt=determinants(h)
    if not opt:return standard(L,O)
    cost=[sum(sum(bool(x) for x in J.const(L[i,j]).v[1:]) for i in range(4)) for j in range(12)]
    def score(k):
        p,d=k
        # Constant pivot columns avoid all series divisions, and residual
        # minors with small constant denominators keep integral features small.
        support=sum(cost[j] for j in p)
        return support,max(abs(int(d.p)).bit_length(),int(d.q).bit_length()),p
    p,_=min(opt,key=score);mates=[b^1 for b in p];blocks=[k for k in range(6) if 2*k not in p and 2*k+1 not in p]
    ts=[2*k for k in blocks]+[2*k+1 for k in blocks]
    r=np.zeros((4,12),dtype=object);r[:,ts]=np.eye(4,dtype=int)
    A=L@O;r[:,mates]=-(eliminate(A[:,mates])@A[:,ts]).T
    jr=np.array([[0,0,1,0],[0,0,0,1],[-1,0,0,0],[0,-1,0,0]],dtype=int)
    assert not np.any(r@O@L.T) and np.array_equal(r@O@r.T,jr)
    return r,O@r.T@(-jr)
standard=J.dar
@contextmanager
def simple():
    old=J.dar;J.dar=dar
    try:yield
    finally:J.dar=old
def inspect(j,i,th):
    import B6_exact_pull as ep
    d=ep.af.shortlist(j,th,0);old=cut.F;cut.F=J
    try:
        with simple():L,R,rf,pre,s=cut.frame(j,i,4,th,ep.XI,ep.FLAGS[0],d)
    finally:cut.F=old
    return max((max(abs(int(fmpq(z).p)).bit_length(),int(fmpq(z).q).bit_length()) for k in R.flat for z in J.const(k).v),default=0)
if __name__=='__main__':
    import sys
    print(inspect(*map(int,sys.argv[1:4])))



