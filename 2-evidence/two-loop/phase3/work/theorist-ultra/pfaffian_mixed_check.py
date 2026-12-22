"""Two-fermion component comparison against an independent Pauli chain."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from pathlib import Path
from hashlib import sha256
import bottom_pfaffian as pf

ct=pf.ct
s,r,B,bc=ct.s,ct.r,ct.b,ct.bc
point,order=pf.point,pf.order
HERE=Path(__file__).resolve().parent


@lru_cache(maxsize=None)
def parts(t):
    ps,_=s.waves(order,point,F(t))
    fL=s.derivative(ps[0],bc.tester(pf.left,ps[0]),1)
    fR=s.derivative(ps[-1],bc.tester(pf.right,ps[-1]),-1)
    return ps,fL,fR


@lru_cache(maxsize=None)
def start(t,a):
    ps,_,fR=parts(t)
    out=s.spin({32*(5+a)+16:1},fR,ps[4])
    return tuple(out.items())


@lru_cache(maxsize=None)
def step(t,j,a,prev):
    ps,_,_=parts(t)
    T=tuple(5+k for k in order if k not in (j,a))
    h=tuple(x-y for x,y in zip(ps[j+1],ps[j]))
    f=s.derivative(h,{B.wedge(T)[0]:1},1)
    return tuple(s.spin(dict(prev),f,ps[j]).items())


@lru_cache(maxsize=None)
def final(t,a,prev):
    _,fL,_=parts(t)
    z=s.add(*((v,r.operate(dict(prev),lambda k:r.vertex(B.items(f),k))) for f,v in fL.items()))
    sp={k:c for j,c in z.items() for i,k in [divmod(j,32)] if i==a}
    return -ct.beta({1:1},sp)/4


def direct(t,axes):
    z=start(t,axes[4])
    for j in (3,2,1): z=step(t,j,axes[j],z)
    return final(t,axes[0],z)


if __name__=="__main__":
    assert sha256((HERE/"bottom_pfaffian.py").read_bytes()).hexdigest()=="63e20aa0a27cf31d9a9ba630d91cc7516f639d753e79c04b881daf8a15612210"
    f=pf.coordinates()
    unit=pf.bosonic(pf.seed)
    total=nz=0
    values=[]
    for axes in product(*(tuple(a for a in order if a!=i) for i in order)):
        expect=unit*f(tuple((i in (0,4),a) for i,a in enumerate(axes)))
        actual=direct(1,axes)
        if actual and len(values)<4: values.append((axes,actual,expect))
        assert actual==expect and direct(-1,axes)==-expect,(axes,actual,expect)
        total+=1; nz+=bool(actual)
    print("checked",total,"nonzero",nz,values)
