"""Spin(7) fibre test modulo 1009 on four-plane frames."""
from itertools import combinations
from functools import cache
from fractions import Fraction
import sys
from B5_fourspan_positive import S,R,projection,ARCH
P=1009

def residue(v):
    q=Fraction(v);return q.numerator*pow(q.denominator,-1,P)%P

def scale(v):
    return {m:residue(x) for m,x in v.items() if residue(x)}

def put(v,m,c):
    x=(v.get(m,0)+c)%P
    if x:v[m]=x
    elif m in v:del v[m]

@cache
def matrices():
    out=[]
    for b in (1,2,3):
        c,d=[i for i in (1,2,3) if i!=b]
        for sign in (1,-1):
            f=sign*(-1)**(b-1)
            cells=[]
            for i,j,s in ((0,b,1),(b,0,-1),(c,d,f),(d,c,-f)):
                for k in range(3):
                    lo=6*i+k;hi=6*j+k+3
                    cells.append(((1<<lo)|(1<<hi),s if lo<hi else -s))
            out.append((sign,tuple(cells)))
    return out

def apply(v,sign,cells):
    out={}
    for m,x in v.items():
        for n,c in cells:
            z=m&n
            if not z:put(out,m|n,R.sg(n,m)*c*x)
            elif z==n:put(out,m^n,sign*R.sg(n,m^n)*c*x)
    return out

def c7(v,a,shift=0):
    # SL4 Casimir is a(a+4) on the spherical a space. Each chosen
    # additional generator has squared eigenvalue sign on one spinor.
    out={m:(a*(a+4)-shift)*x%P for m,x in v.items() if (a*(a+4)-shift)*x%P}
    for sign,cells in matrices():
        for m,x in apply(apply(v,sign,cells),sign,cells).items():
            put(out,m,sign*pow(4,-1,P)*x)
    return out

def test(v,a,allowed):
    for c in allowed:v=c7(v,a,c)
    return v

def first():
    z6=scale(S.highest(6,1)[0][0]);z10=S.highest(10,2)[0]
    # The retained high coordinate of basis vector 1 is -5/4.
    z10=scale(projection(z10[1],10,3))
    twins=[(z6,scale(S.dual(z6))),(z10,scale(S.dual(z10)))]
    for lab in [[(0,1),(1,-1),(2,-1)],[(2,-1),(0,1),(1,1)]]:
        w=[]
        for x,dual in twins:
            v=x.copy()
            for m,c in dual.items():put(v,m,-c)
            w.append(test(scale(S.S.change(v,lab)),3,[28,42]))
        print('first',lab,[len(z) for z in w],flush=True)
        if w[0]:
            m=min(w[0]);r=w[1].get(m,0)*pow(w[0][m],-1,P)%P
            print('first read',m,w[0][m],w[1].get(m,0),r,flush=True)
            assert w[1]=={m:r*v%P for m,v in w[0].items()}

if __name__=='__main__':first()
