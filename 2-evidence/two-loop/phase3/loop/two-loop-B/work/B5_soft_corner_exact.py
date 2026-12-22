"""Exact two-corner read of the two hard-only sextic predecessors."""
from itertools import combinations,product
from functools import cache
from B5_soft_tate_weights import nmod_mat
from flint import fmpq_mat
def det(a,b):return a[0]*b[1]-a[1]*b[0]
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def pred(P):
    n=[]
    for i in range(4):
        j,k,l=[v for v in range(4) if v!=i];n.append((-1)**i*det(sub(P[k],P[j]),sub(P[l],P[j])))
    t=sum(h*p[2] for h,p in zip(n,P))**3
    return t*sum(x*x for x in n)**2,t*sum(x**4 for x in n)
@cache
def sample(a,b,w,balanced=False):
    p=[(1,0,0),(0,1,0),(-1-b,-1-a-2*b,-1-w),(0,a,1),(b,2*b,w)]
    if balanced:
        # Three times all three coordinate rows maintains integral flags.
        p=[(3-b,-a-2*b,-1-w),(-b,3-a-2*b,-1-w),(-3-b,-3-a-2*b,-1-w),(0,3*a,3),(3*b,6*b,3*w)]
    res=[0,0]
    for i,j in combinations(range(5),2):
        rest=[x for x in range(5) if x not in (i,j)]
        z=pred([add(p[i],p[j])]+[p[k] for k in rest]);d=(-1)**(i+j)*det(p[i],p[j])
        for h in range(2):res[h]+=d*z[h]
    return res
@cache
def V(n):return fmpq_mat([[i**j for j in range(n)] for i in range(n)]).inv()
def read(i,j,k,balanced=False):
    return [sum(V(17)[i,a]*V(17)[j,b]*V(4)[k,w]*sample(a,b,w,balanced)[h] for a,b,w in product(range(17),range(17),range(4))) for h in (0,1)]
def run(balanced=False):
    a=read(0,3,0,balanced);b=read(1,2,1,balanced);print('exact 3330 / 3321 symmetric-cubic',a,b,flush=True)
    assert a[0] and b[0] and 7*a[0]==12*a[1] and 7*b[0]==12*b[1]
    assert fmpq_mat([a,b]).rank()==1
if __name__=='__main__':run();run(True)



