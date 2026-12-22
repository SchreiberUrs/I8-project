"""Hamiltonian mapping-cone and secondary-obstruction signs in a finite BFV algebra.

Even variables q,p; odd c0,c1,P0,P1 with symmetric canonical brackets.
The examples verify transfer of a truncated deformation, including a genuinely
nonclosed second-order term. The examples are sign controls, not CJS inputs.
"""
from fractions import Fraction as Q
from itertools import product
import json


def add(*parts):
    out={}
    for a in parts:
        for m,x in a.items():out[m]=out.get(m,0)+x
    return {m:x for m,x in out.items() if x}


def scale(a,k):
    return {m:k*x for m,x in a.items() if k*x}


def mono(q=0,p=0,mask=0,k=1):
    return {(q,p,mask):Q(k)} if k else {}


def parity(a):
    types={m[2].bit_count()%2 for m in a}
    if not types:return 0
    assert len(types)==1
    return types.pop()


def mul(a,b):
    out=[]
    for (q,p,s),u in a.items():
        for (i,j,t),v in b.items():
            if s&t:continue
            sign=(-1)**sum((t&((1<<r)-1)).bit_count() for r in range(4) if s&(1<<r))
            out.append(mono(q+i,p+j,s|t,sign*u*v))
    return add(*out)


def deriv(a,i):
    out=[]
    for (q,p,s),x in a.items():
        if i==0 and q:out.append(mono(q-1,p,s,q*x))
        elif i==1 and p:out.append(mono(q,p-1,s,p*x))
        elif i>=2:
            bit=1<<(i-2)
            if s&bit:out.append(mono(q,p,s^bit,x*(-1)**(s&(bit-1)).bit_count()))
    return add(*out)


def pb(a,b):
    sign=(-1)**(1+parity(a))
    parts=[mul(deriv(a,0),deriv(b,1)),scale(mul(deriv(a,1),deriv(b,0)),-1)]
    for i,j in ((2,4),(4,2),(3,5),(5,3)):
        parts.append(scale(mul(deriv(a,i),deriv(b,j)),sign))
    return add(*parts)


def serial(x):
    return sorted([q,p,s,str(y)] for (q,p,s),y in x.items())


def algebra():
    samples=[mono(1),mono(0,1),mono(1,2,1),mono(2,1,2),mono(1,0,3),mono(0,1,4),
             mono(0,0,8),mono(1,2,7),mono(0,0,5),mono(1,0,12),mono(0,1,6)]
    checks=0
    for f,g,h in product(samples,repeat=3):
        s=(-1)**(parity(f)*parity(g))
        assert not add(pb(f,g),scale(pb(g,f),s))
        assert pb(f,pb(g,h))==add(pb(pb(f,g),h),scale(pb(g,pb(f,h)),s))
        checks+=1
    return checks


def deformation():
    c,d,K=mono(mask=1),mono(mask=2),mono(mask=4)
    omega=[mul(c,mono(0,1)),add(mul(c,mono(2,1)),mul(d,mono(0,2))),mul(d,mono(2,2,k=2))]
    H=[pb(o,K) for o in omega]
    ans=[]
    for a in range(5):
        pairs=[(i,j) for i,j in product(range(3),repeat=2) if i+j==a]
        b=scale(add(*(pb(omega[i],omega[j]) for i,j in pairs)),Q(1,2))
        v=add(*(pb(H[i],omega[j]) for i,j in pairs))
        assert v==pb(K,b)
        if a<3:assert not b and not v
        ans.append(dict(order=a,nilpotency=serial(b),time_conservation=serial(v)))
    assert pb(omega[0],omega[2])==mono(1,2,3,-4)
    assert ans[3]['nilpotency']==serial(mono(3,2,3,4))
    assert ans[3]['time_conservation']==serial(mono(3,2,2,4))
    delta=lambda u:pb(omega[0],u)
    iota=lambda u:pb(K,u)
    time=lambda u:pb(H[0],u)
    checks=0
    for q,p,s in product(range(3),range(3),range(16)):
        u=mono(q,p,s)
        assert time(u)==add(delta(iota(u)),iota(delta(u)))
        assert not delta(delta(u))
        assert add(time(u),scale(delta(iota(u)),-1))==iota(delta(u))
        checks+=1
    # Minimal two-generator example with zero undeformed differential.
    oo=[{},mul(c,mono(1)),mul(d,mono(0,1))]
    b=pb(oo[1],oo[2])
    assert b==mono(mask=3) and pb(K,b)==d
    return dict(curvatures=ans,nonclosed_order2=serial(pb(omega[0],omega[2])),
                cone_homotopies=checks,nontrivial_toy_charge_component=serial(b),
                nontrivial_toy_conservation_component=serial(pb(K,b)))


if __name__=='__main__':
    print(json.dumps(dict(graded_Jacobi_fixtures=algebra(),secondary_transfer=deformation()),indent=2))
