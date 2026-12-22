"""Fit and test the complete form short bubble on independent noncollinear
Witt-frame momenta, including nontransverse C and a null q. The two different
internal metric/form assignments are evaluated explicitly.
"""
from A0012_complete_short_bubble import *
from random import Random
from flint import fmpq_mat
def mer(q,k,C):
    l=add(q,scale(-1,k));z=values(q,k,C)
    # Reverse the physical short-path species. Only its external form leg
    # and the internal differentiated form momentum enter the two stresses.
    F0=exterior(vec(q),C);H=[stress(F0,exterior(vec(l),{m:1})) for m in M3]
    other=F()
    for i,m in enumerate(M3):
        j,s=dualmask(m);other+=F(s,2)*hpair(H[i],H[IX3[j]])
    a,b,c,d=z;val=c/F((4*81)**2)-2*d/F(12**2)-a-b-other
    return val,inner(F0,lower(F0)),SR.selfdot(k)+SR.selfdot(l),sum(x*l[G['dual'](i)] for i,x in enumerate(k))
def main():
    t=perf_counter();q=unit(11,10);u=[add(unit(11,i),unit(11,5+i)) for i in range(5)];C=wave(u[1:4])
    pts=[mer(q,k,C) for k in ((0,)*11,u[0])]
    A=fmpq_mat([[x,y] for v,n,x,y in pts]);b=fmpq_mat([[str(F(v,n))] for v,n,x,y in pts]);alpha,beta=map(lambda y:F(str(y)),A.solve(b).entries())
    rng=Random(150921);controls=[]
    for j in range(7):
        if j==6:q=unit(11,0)
        else:q=tuple(rng.randrange(-2,3) for _ in range(11))
        k=tuple(rng.randrange(-2,3) for _ in range(11));C={m:rng.choice((-2,-1,1,2)) for m in rng.sample(list(M3),12)}
        # Add a four-term wave of nonzero norm on most of the test points.
        for m,v in wave(u[1:4]).items():C[m]=C.get(m,0)+v
        v,n,x,y=mer(q,k,C);oracle=n*(alpha*x+beta*y);assert v==oracle,(j,v,oracle)
        controls.append([str(i) for i in (SR.selfdot(q),x,y,n,v)])
    print(json.dumps(dict(isotropic_coefficients=[str(alpha),str(beta)],fit=[[str(i) for i in it] for it in pts],
       off_shell_holdouts=controls,seconds=perf_counter()-t,
       scalar='full two-C current, in the relative Majorana sign units, equals <q wedge C,q wedge C> times [a*(k^2+l^2)+b*k.l], l=q-k. Seven independent tests include a null-q point.'),indent=2))
if __name__=='__main__':main()
