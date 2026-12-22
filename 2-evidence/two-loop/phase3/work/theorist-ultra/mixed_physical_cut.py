"""Direct mixed CJS five-vertex path with one external bottom gravitino."""
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
from itertools import permutations
from pathlib import Path
import sys
import bottom_susy as s

r=s.r
b=s.b
bc=s.bc
HERE=Path(__file__).resolve().parent
PIN="fa3002fbb2fe6ec2499c058b7700d036d71a8b25df6368e4288061dbdd982baf"
xi=10
# delta_xi A_4 = f_2 times the degree-one spinor e_4.
odd_vec=7
odd_mask=16
odd={32*odd_vec+odd_mask:1}


@lru_cache(maxsize=None)
def triple(t,v,w,m):
    return r.blade((t,v,w),m)


def gravity_current(H,h,p):
    z=defaultdict(int)
    for key,c in H.items():
        u,v=b.sym_indices(key)
        for a,d in (((u,v),(v,u)) if u!=v else ((u,v),)):
            for w in range(11):
                t=r.dual(w)
                x=h[r.dual(d)]
                if x:
                    for n,g in triple(t,a,odd_vec,odd_mask): z[32*w+n]-=c*x*g/2
                if d==r.dual(odd_vec):
                    for i,x in enumerate(h):
                        if x:
                            for n,g in triple(t,i,a,odd_mask): z[32*w+n]-=c*x*g/2
                for i,x in enumerate(p):
                    if x:
                        for m,g in r.blade((d,i),odd_mask):
                            for n,g2 in triple(t,a,odd_vec,m): z[32*w+n]-=c*x*g*g2/4
    return r.clean(z)


def mix(z,h,pl,pr):
    H={k:c for k,c in z.items() if k<0}
    C={k:c for k,c in z.items() if k>0}
    m=s.spin(odd,s.derivative(pr,C,-1),pl)
    J=gravity_current(H,h,pr)
    grav=s.add(*((-a/81,r.operate(J,lambda j:r.prop(i,j))) for i,a in enumerate(pl) if a))
    return s.add((1,m),(1,grav))


def run(o,point,source,smoothed=None):
    if smoothed is not None:
        ps,fs=s.waves(o,point,Q(smoothed))
        C=bc.tester(source,ps[5])
    else:
        d=sum(point)
        ps=[tuple(Q(v,d) for v in node)+(Q(0),)*5+(Q(1),) for node in r.cut.routed(o,point)]
        fs=[{b.wedge(bc.forms[i])[0]:Q(1)} for i in o]
        C={b.wedge(source)[0]:Q(1)}
    Z=C
    R=s.Qbos(ps[5],C,xi)
    M={}
    for j in range(4,-1,-1):
        pl,pr=ps[j],ps[j+1]
        if o[j]==4:
            assert s.superflux(fs[j],xi)==odd
            M=mix(Z,tuple(x-y for x,y in zip(pr,pl)),pl,pr)
        elif j<o.index(4):
            M=s.spin(M,fs[j],pl)
        R=s.spin(R,fs[j],pl)
        Z=s.bos(Z,fs[j],pl,pr)
    W=s.Qbos(ps[0],Z,xi)
    if smoothed is not None:
        return tuple(s.quotient(z,ps[0]) for z in (W,R,M))
    return W,R,M


def main():
    assert sha256((HERE/'bottom_susy.py').read_bytes()).hexdigest()==PIN
    source=(0,1,2)
    for order in ((0,1,2,3,4),(0,2,4,3,1),(4,0,1,2,3),(2,4,3,0,1)):
        W,R,M=run(order,bc.point,source,1)
        resid=s.add((1,W),(-1,R),(-1,M))
        assert not resid, (order,resid)
        print("sample",order,
              tuple(z.get(289,0) for z in (W,R,M)),flush=True)
    if '--integral' in sys.argv:
        parts=[Q(0)]*3
        counts=[0]*3
        rule=r.cut.quadrature()
        for o in permutations(range(5)):
            values=[Q(0)]*3
            for p,w in rule:
                wrm=run(o,p,source)
                for j,z in enumerate(wrm): values[j]+=w*z.get(289,0)
            assert values[0]==values[1]+values[2],(o,values)
            for j,v in enumerate(values):
                parts[j]+=v
                counts[j]+=bool(v)
        assert parts==[Q(13,15120),-Q(191,30240),Q(31,4320)]
        assert counts==[34,32,49]
        print("labelled Q_out,Q_in,mixed; nonzero ordering counts",parts,counts,flush=True)
    if '--shells' in sys.argv:
        checks=0
        for o in permutations(range(5)):
            for t in (-1,1):
                W,R,M=run(o,bc.point,source,t)
                assert not s.add((1,W),(-1,R),(-1,M)),(o,t)
                expect=run(o,bc.point,source)[2].get(289,0)
                assert M.get(289,0)==t*expect
                checks+=1
        print("complete mixed output on honest cuts",checks,flush=True)


if __name__=='__main__':
    main()
