"""Take the other two pure negative high legs to their constant terms for
the actual homogeneous sextic directions. A hard emitter is regular at both
origins. For a high emitter i, multiply its cut by t_i^3: a polynomial of
degree at most 40 remains. Here only actual local sextic lower changes enter.
The second soft gravitino is on leg 6, in the same fixed-five-plane multiplet.
"""
from A0010_angular_read import *
from functools import cache
from math import factorial
from time import process_time
@cache
def weights(n,p=3):
    # Coefficient of x^p in the Lagrange basis at 1,...,n.
    out=[]
    for i in range(1,n+1):
        a=[F(1)]+[F(0)]*p
        for j in range(1,n+1):
            if j!=i:a=[(int(k>0)*a[k-1]-j*a[k])/(i-j) for k in range(p+1)]
        out.append(a[-1])
    assert all(sum(a*i**k for i,a in enumerate(out,1))==int(k==p) for k in range(n))
    return out
def measure(j,theta,kappa,direction,low=1,degree=40):
    base=[0,0,0,low];other=[k for k in (3,4,5) if k!=j]
    def sample(i,s=0):
        b=base.copy()
        if i in other:b[i-3]=s
        d=setup(b,j,theta,kappa,direction,(2,6))
        return [v.q[3] for v in residue(d,j,i,False,emitter_scale=(s if i in other else None))[1:]]
    hard=[sample(i) for i in (0,1,2,6)]
    soft=[];checks=[];ww=weights(degree+1)
    for i in other:
        points=[]
        for s in range(1,degree+2):
            if s%8==1:controls()
            points.append([v*s**3 for v in sample(i,s)])
        # Finite difference at maximum degree bounds the fitted polynomial.
        # Record the exact detected degree per homogeneous direction.
        seq=points[:];deg=[0]*8
        for k in range(degree+1):
            for c in range(8):
                if seq[0][c]:deg[c]=k
            seq=[[y-x for x,y in zip(a,b)] for a,b in zip(seq,seq[1:])]
        checks.append(deg)
        soft.append([sum(a*v for a,v in zip(ww,vs)) for vs in zip(*points)])
    return dict(soft_leg=j,theta=theta,kappa=kappa,low=low,angular_direction=direction,
                soft_emitter_degrees=checks,hard_emitters=[[str(x) for x in r] for r in hard],
                soft_emitters=[[str(x) for x in r] for r in soft],
                values=[str(sum(z)) for z in zip(*(hard+soft))])
if __name__=='__main__':
    now=process_time()
    v=measure(3,1,2,[2,3,-1,4]);v['cpu_seconds']=round(process_time()-now,2)
    print(json.dumps(v,indent=2))
