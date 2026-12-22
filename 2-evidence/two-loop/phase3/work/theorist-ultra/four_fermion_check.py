"""Four external bottom gravitini through both metric and form intermediate states."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations,combinations_with_replacement,product
from pathlib import Path
from functools import lru_cache
from hashlib import sha256
import seven_leg_pfaffian as v
import seven_fermion_check as chk
p,ct,r,B=v.pf,v.ct,v.r,v.B
s,bc=ct.s,ct.bc
HERE=Path(__file__).resolve().parent
PINS={"seven_leg_pfaffian.py":"e01e085269f4acf4fa9283e5368a60755cf7a53ff804cbb85e06846cb8f93aaf",
      "seven_fermion_check.py":"4798865d20b27aa3554408c00a7d0dc716cd6d3dfcb66148e02ff656901c2d40"}


def grav(H,h,pr,odd):
    x,m=odd
    z=defaultdict(Q)
    for key,c in H.items():
        u,v=B.sym_indices(key)
        for a,d in (((u,v),(v,u)) if u!=v else ((u,v),)):
            for w in range(11):
                y=r.dual(w)
                if h[r.dual(d)]:
                    for n,g in r.blade((y,a,x),m): z[32*w+n]-=c*h[r.dual(d)]*g/2
                if d==r.dual(x):
                    for k,t in enumerate(h):
                        if t:
                            for n,g in r.blade((y,k,a),m): z[32*w+n]-=c*t*g/2
                for k,t in enumerate(pr):
                    if t:
                        for n,g in r.blade((d,k),m):
                            for n2,g2 in r.blade((y,a,x),n): z[32*w+n2]-=c*t*g*g2/4
    return r.clean(z)


def to_spin(z,h,pl,pr,odd):
    H={k:c for k,c in z.items() if k<0}; C={k:c for k,c in z.items() if k>0}
    x,m=odd
    V=grav(H,h,pr,odd)
    return s.add((1,s.spin({32*x+m:1},s.derivative(pr,C,-1),pl)),
                 *((-c/81,r.operate(V,lambda j:r.prop(i,j))) for i,c in enumerate(pl) if c))


def from_spin(z,h,pl,odd):
    x,m=odd
    row={32*r.dual(j//32)+(31-j%32):c*ct.pairing_sign(j%32) for j,c in z.items()}
    def pair(A): return sum(c*row.get(j,0) for j,c in A.items())
    out={}
    minus=tuple(-x for x in pl)
    for I in combinations(range(11),3):
        mask=B.wedge(I)[0]; F=s.derivative(pl,{mask:Q(1)},1)
        W=s.add(*((d,dict(r.vertex(B.items(f),32*x+m))) for f,d in F.items()))
        a=Q(pair(W),4)
        if a:
            k,sg=B.lowered(mask); out[k]=sg*a
    metric={}
    for i,j in combinations_with_replacement(range(11),2):
        J=grav({B.sym(i,j):Q(1)},h,minus,odd)
        a=pair(J)
        if a: metric[B.sym(r.dual(i),r.dual(j))]=a*(1+int(i==j))
    trace=sum(metric.get(B.sym(i,r.dual(i)),0) for i in range(11))
    for i,j in B.metric:
        k=B.sym(i,j)
        metric[k]=metric.get(k,0)-Q(trace,9)
    out.update(r.clean(metric))
    return out


@lru_cache(maxsize=None)
def right_half(t,mark3,mark4):
    ps,_=s.waves(p.order,p.point,Q(t))
    C=bc.tester(p.right,ps[-1])
    z=s.spin({32*(5+mark4)+16:1},s.derivative(ps[5],C,-1),ps[4])
    h=tuple(q-u for q,u in zip(ps[4],ps[3]))
    return from_spin(z,h,ps[3],(5+mark3,8))


def run(t,axes):
    ps,_=s.waves(p.order,p.point,Q(t))
    z=right_half(t,axes[3],axes[4])
    f=lambda j:tuple(b-a for a,b in zip(ps[j],ps[j+1]))
    T=tuple(5+j for j in range(5) if j not in (2,axes[2]))
    F=s.derivative(f(2),{B.wedge(T)[0]:Q(1)},1)
    outputs=[]
    for flag in (False,True):
        cut={k:c for k,c in z.items() if (k<0)==flag}
        Z=s.bos(cut,F,ps[2],ps[3])
        V=to_spin(Z,f(1),ps[1],ps[2],(5+axes[1],2))
        value=chk.mixed_left(t,1,axes[0],V,ps)
        assert not value or isinstance(value,Q)
        outputs.append(Q(value))
    return tuple(outputs)


if __name__=="__main__":
    for n,h in PINS.items(): assert sha256((HERE/n).read_bytes()).hexdigest()==h
    coord=v.make(p.order,p.point,p.seed,p.left,p.right)
    unit=p.bosonic(p.seed)
    import sys
    full='--full' in sys.argv
    active=[]; both=[]; checks=0; nonzero=0
    for a in product(*(tuple(j for j in p.order if j!=i) for i in p.order)):
        st=tuple((i!=2,j) for i,j in enumerate(a))
        expected=unit*coord(((False,1),)+st+((False,4),))
        if not full and not expected: continue
        for t in (1,-1):
            C,H=run(t,a)
            assert C+H==t*expected,(a,t,C,H,expected)
            checks+=1
        nonzero+=bool(expected)
        if C and H and len(both)<3: both.append((a,expected,-C,-H))
        active.append((a,expected,C,H))
        if not full and len(active)==12: break
    print("direct signed four-gravitino checks",checks,"nonzero configurations",nonzero,"examples with both intermediate sectors",both,flush=True)
