"""Complete reference-frame diagonal form of the neutral raw Rarita matrix."""
from fractions import Fraction as Q
from hashlib import sha256
import raw_neutral_chart as v
pf,s,r,B,ct=v.pf,v.s,v.r,v.B,v.pf.ct
f=v.bp.filt
base=v.base


def diagonal(z,F,h,a):
    eta,U,rho=f.split(z,base)
    e={16:Q(1)}; ff=dict(F)
    g=s.add((Q(1,12),ct.gamma(e,ct.gamma(ff,eta))))
    t=s.add((Q(1,12),ct.gamma(ff,ct.gamma(e,rho))))
    phys=s.add((8,pf.expected(U,True,h,a,Q(1))))
    return f.join((g,phys,t),base)


def flat(F,odd,z):
    return v.contract(z,dict(F),base,base,odd)


def check(h,a):
    c=v.hc.form(h,a); F=tuple(s.derivative(h+(0,)*6,c,1).items())
    for odd in (False,True):
        fields=range(352) if odd else v.bp.allH+v.bp.allC
        for j in fields:
            z=f.prop(base,{j:Q(1)}) if odd else {j:Q(1)}
            Y=flat(F,odd,z)
            for n in (1,2,3,4):
                H=tuple(n*x for x in h)
                assert Y==v.step(z,H,F,odd),(j,n,odd)
            if odd: assert Y==diagonal(z,F,h,a),(j,odd)
    print("frozen tangent and complete spin diagonal",h,a,flush=True)


if __name__=="__main__":
    assert sha256((pf.HERE/"raw_neutral_chart.py").read_bytes()).hexdigest()=="d8f795d5a7aa45c4d7b0fb13d2c1e17409ed8a533686f5a30b32707244b10d16"
    check((1,0,0,0,0),(0,1,0,0,0))
    check((1,1,1,1,0),(-2,0,-1,-2,0))

