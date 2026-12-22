"""Weight-20 independent quintic starts in the four-plane Gram return."""
from B6_quintic_count import count
from B4_five import G,op
from itertools import combinations
from fractions import Fraction as F
from B5_soft_tate_weights import nmod_mat
from flint import fmpq_mat
def det(a,b):return a[0]*b[1]-a[1]*b[0]
def pol(l,t):
    def a(i,j):return det(l[i],l[j])
    def b(i,j):return det(t[i],t[j])
    def s(i,j):return a(i,j)*b(i,j)
    assert all(sum(x[i]*y[j] for x,y in zip(l,t))==0 for i in (0,1) for j in (0,1))
    E=0;M=0
    for i,j in combinations(range(5),2):
        k,m,n=[z for z in range(5) if z not in (i,j)]
        E+=a(i,j)*b(i,j)**5*(b(k,m)*b(m,n)*b(n,k))**2
        M+=s(i,j)**3*s(k,m)*s(m,n)*s(n,k)
    D=fmpq_mat([[s(i,j) for j in range(4)] for i in range(4)]).det()
    S=sum(s(i,j)**2 for i,j in combinations(range(5),2))
    return E,M,str(D*S)
def run():
    from B4_five import op
    l=[(7,0),(0,7),(6,-2),(-2,3),(-3,-6)]
    t=[tuple((1 if i<2 else -1)*v for v in u) for i,u in enumerate(l)]
    e,m,d=pol(l,t);assert e==m==pol(t,l)[0] and e and d=='0'
    l0=[(1,0),(0,1),(1,1),(1,-2),(2,3)];t1=[(1,2),(3,-2),(-1,3)]
    t0=[tuple(-sum(l0[k+2][j]*u[i] for k,u in enumerate(t1)) for i in range(2)) for j in range(2)]+t1
    ee,mm,dd=pol(l0,t0);assert ee and dd!='0'
    omega2={k:F(v,2) for k,v in op(op({0:1},True),True).items()}
    def projector(v):
        v2=G(G(v));v4=G(G(v2));return {k:v2.get(k,0)+v4.get(k,0) for k in v2.keys()|v4.keys() if v2.get(k,0)+v4.get(k,0)}
    vv={0:F(1),255:F(1),**{k:v/3 for k,v in omega2.items()}}
    assert not projector(vv),projector(vv)
    return dict(count=count(),three_span_equal_extreme_middle=(e,m),four_span=(ee,mm,dd),angular2_empty=[str(projector({i:F(1)})[0]) for i in (0,255)]+[str(projector(omega2)[0])])
if __name__=='__main__':print(run())


