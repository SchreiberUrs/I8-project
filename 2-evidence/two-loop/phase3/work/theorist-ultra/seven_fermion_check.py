"""Direct RS and mixed-vertex tests of the seven-leg polarization convention."""
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations,product
from pathlib import Path
import seven_leg_pfaffian as v

p,ct,r=v.pf,v.ct,v.r
s,B,bc=ct.s,ct.b,ct.bc
HERE=Path(__file__).resolve().parent


def right_spinor(j,ps):
    right=ps[-1]
    e=s.add((1,{32*j+30:1}),(-right[5+j]/right[0],{160+30:1}))
    return s.add(*((c/(81*right[0]),r.operate(e,lambda n:r.prop(i,n)))
                   for i,c in enumerate(right) if c))


def mixed_left(t,i,psi,direct,ps):
    C=bc.tester(tuple(j for j in v.U if j!=i),ps[0])
    f=s.derivative(ps[0],C,1)
    z=s.add(*((a,r.operate(direct,lambda n:r.vertex(B.items(k),n))) for k,a in f.items()))
    spin={k:a for j,a in z.items() for u,k in [divmod(j,32)] if u==psi}
    return -ct.beta({1:1},spin)/4


def main():
    assert sha256((HERE/"seven_leg_pfaffian.py").read_bytes()).hexdigest()=="e01e085269f4acf4fa9283e5368a60755cf7a53ff804cbb85e06846cb8f93aaf"
    T=v.make(p.order,p.point,p.seed,p.left,p.right)
    unit=p.bosonic(p.seed); order=p.order
    d=sum(p.point); ns=r.cut.routed(order,p.point)
    al,ar=F(ns[0][0],d),F(ns[-1][0],d)
    checks=[0]*3; nz=[0]*3; examples=[[],[],[]]
    for a in product(*(tuple(j for j in order if j!=i) for i in order)):
        ext=tuple((False,j) for j in a)
        forms=r.forms_for(a)
        for j in v.U:
            raw=r.chain(order,forms,p.point,32*j+30)
            for i in v.U:
                value=F(raw.get(32*(5+i)+1,0),(-4)**5*81**6*d**5*al*ar)
                coord=unit*T(((True,i),)+ext+((True,j),))
                assert value==-coord,(a,i,j,value,coord)
                checks[0]+=1; nz[0]+=bool(value)
                if value and len(examples[0])<2: examples[0].append((a,i,j,value))
    for t in (1,-1):
        ps,fs=s.waves(order,p.point,F(t))
        for i in v.U:
            I=tuple(j for j in v.U if j!=i)
            for psi in (0,1,2,3):
                odd={32*(5+psi)+16:1}
                z=s.spin(odd,s.derivative(ps[5],bc.tester(I,ps[5]),-1),ps[4])
                for n in (3,2,1,0): z=s.spin(z,fs[n],ps[n])
                ext=tuple((False,a) for a in p.seed[:4])+((True,psi),)
                for j in v.U:
                    # Correct the outgoing test direction by its order-two f0 part too.
                    value=(z.get(32*(5+j)+1,0)-ps[0][5+j]/ps[0][0]*z.get(1,0))/al
                    coord=unit*T(((True,j),)+ext+((False,i),))
                    assert value==-t*coord,(i,psi,j,value,coord)
                    checks[1]+=1; nz[1]+=bool(value)
                    if value and len(examples[1])<2: examples[1].append((i,psi,j,value))
        for j in v.U:
            z=right_spinor(j,ps)
            for n in (4,3,2,1): z=s.spin(z,fs[n],ps[n])
            for psi in v.U:
                ext=((True,psi),)+tuple((False,a) for a in p.seed[1:])
                for i in v.U:
                    value=mixed_left(t,i,psi,z,ps)
                    coord=unit*T(((False,i),)+ext+((True,j),))
                    assert value==t*coord,(i,psi,j,value,coord)
                    checks[2]+=1; nz[2]+=bool(value)
                    if value and len(examples[2])<2: examples[2].append((i,psi,j,value))
    print("RS/RS, RS/C, C/RS counts",checks,"nonzero",nz,"examples",examples)


if __name__=="__main__": main()
