"""Three nonzero longitudinal momenta: a light-cone tensor as two exterior substitutions."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations_with_replacement
from hashlib import sha256
import screen_fock as sf
pf,B,ct,s,r=sf.pf,sf.B,sf.ct,sf.s,sf.r

def sub(X,lft,rgt):
    ans={}
    for mask,c in X.items():
        z={0:c}
        for bit in sf.bits(mask):
            z=sf.wedge(z,{bit:lft,bit<<8:rgt})
        ans=s.add((1,ans),(1,z))
    return ans


def sigma(X,z):
    out={}
    for m,c in X.items():
        i,j=m%256,m//256
        a=z.get(255^j,0)
        if a: out[i]=out.get(i,0)+c*a*sf.sign(j,255^j)
    return r.clean(out)


def metric(w):
    return {B.sym(i,j):w[i]*w[j] for i,j in combinations_with_replacement(pf.E,2) if w[i] and w[j]}


def operator(X,odd,w,kL,kR):
    kA=kL-kR
    kE=-kL*kR*kA
    A=sf.coordinates(X,odd,kA)
    V=sf.coordinates(metric(w),False,kE)
    return sf.wedge(sub(A,1,-1),sub(V,kR,-kL))


def fill(R,h):
    return tuple(x-y for x,y in zip(R,h))


def physical_form(C,h,R,z,odd):
    L=fill(R,h); F=s.derivative(h,C,1)
    Y=pf.move(z,R,1,odd)
    Y=s.spin(Y,F,L) if odd else s.bos(Y,F,L,R)
    return pf.screen(pf.move(Y,L,-1,odd),odd)


def shell(k,w):
    sq=sum(w[i]*w[r.dual(i)] for i in pf.E)
    return tuple(k if j==4 else -Q(sq,2*k) if j==9 else w[j] for j in range(11))


def setup(kL,kR,w,u):
    kC=kR-kL
    h=shell(kC,[kC*x for x in u])
    R=shell(kR,[x+kR*y for x,y in zip(w,u)])
    L=fill(R,h)
    assert L==shell(kL,[x+kL*y for x,y in zip(w,u)])
    return h,L,R


def one(kL,kR,w,u,cs,states):
    kL,kR=Q(kL),Q(kR)
    h,L,R=setup(kL,kR,w,u)
    factors={}
    for C in cs:
        A=pf.move(C,h,1,False)
        T=operator(C,False,w,kL,kR); assert T
        for j in states:
            odd=j.bit_count()%2
            O=physical_form(A,h,R,sf.to_state({j:1},kR),odd)
            y=sf.coordinates(O,odd,kL)
            x=sigma(T,{j:1})
            if not x:
                assert not y,(kL,kR,C,j,x,y)
                continue
            m=next(iter(x)); ratio=Q(y.get(m,0),x[m])
            assert y==s.add((ratio,x)),(kL,kR,C,j,x,y)
            factors.setdefault(odd,ratio); assert ratio==factors[odd],(kL,kR,C,j,ratio,factors)
    return factors


if __name__=="__main__":
    w=(1,0,0,0,0,0,0,0,0,0,0)
    u=(0,)*11
    for kL,kR in ((1,2),(2,3),(-2,-1),(2,5),(-2,3)):
        print("kL,kR,factors",kL,kR,one(kL,kR,w,u,[{14:Q(1)},{448:Q(1)},{(1<<7)|(1<<2)|(1<<10):Q(1)}],range(256)),flush=True)

