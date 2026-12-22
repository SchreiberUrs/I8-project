"""Exact controls for the pure-spinor restriction and normalized cubic pair residue."""
from fractions import Fraction as F
from itertools import product
from B5_eight_ranktwo_endpoint import slots

def area(p,q):
    return p[0]*q[1]-p[1]*q[0]

def add(p,q):
    return tuple(a+b for a,b in zip(p,q))

def sub(p,q):
    return tuple(a-b for a,b in zip(p,q))

def neg(p):
    return tuple(-a for a in p)

def main():
    for m,e,h,t in ((4,10,1,0),(5,8,2,2)):
        assert [(s['N'],s['p'],s['q'],s['lam']) for s in slots(m,e,h,t)]==[(6,1,6,(2,2,2))]
        assert not slots(m,e+3,h-2,t-2)
    v=list(product(range(-2,3),repeat=2))
    count=0
    for p,q in product(v,repeat=2):
        a=area(p,q)
        if not a:continue
        k=neg(add(p,q))
        w=(0,F(1,k[0])) if k[0] else (F(-1,k[1]),0)
        for drift in (0,3):
            wk=add(w,tuple(drift*t for t in k))
            assert area(k,wk)==1
            ym=area(q,wk)*area(p,sub(q,k))+area(p,wk)*area(q,sub(k,p))
            assert ym==-2*a and ym**2==4*a*a
            for xi,xj in ((0,1),(-2,3),(4,4)):
                s=2*(xj*area(q,p)+xi*area(p,q))
                assert s==2*a*(xi-xj)
        count+=1
    print("Both strict-quadric f-predecessor rows empty; both terminal rows (N,p,q)=(6,1,6).")
    print(count,"independent rational pairs, two screen representatives and three scalar mass variations each.")
if __name__=='__main__':main()
