"""Covariant boson-to-Rarita ordinary cubic with a general released on-shell gravitino."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations_with_replacement
import lightcone_cubic as lc
sf,pf,B,ct,s,r=lc.sf,lc.pf,lc.B,lc.ct,lc.s,lc.r
hc=pf.hc


def gravity(H,h,R,psi):
    out=defaultdict(Q)
    for key,c in H.items():
        first,second=B.sym_indices(key)
        for a,d in (((first,second),(second,first)) if first!=second else ((first,second),)):
            for j,coeff in psi.items():
                v,m=divmod(j,32); g=c*coeff
                for w in range(11):
                    t=r.dual(w)
                    y=h[r.dual(d)]
                    if y:
                        for n,b in r.blade((t,a,v),m): out[32*w+n]-=g*y*b/2
                    if d==r.dual(v):
                        for i,x in enumerate(h):
                            if x:
                                for n,b in r.blade((t,i,a),m): out[32*w+n]-=g*x*b/2
                    for i,x in enumerate(R):
                        if x:
                            for n,b in r.blade((d,i),m):
                                for u,f in r.blade((t,a,v),n): out[32*w+u]-=g*x*b*f/4
    return r.clean(out)


def mix(z,psi,h,L,R):
    C={j:c for j,c in z.items() if j>0}
    H={j:c for j,c in z.items() if j<0}
    Pauli=s.spin(psi,s.derivative(R,C,-1),L)
    J=gravity(H,h,R,psi)
    return s.add((1,Pauli),(-1,pf.bp.filt.prop(L,J)))


def coeff(kL,kR): return -Q(kR**2*(kR-kL)**4,1024*kL**2)


def compare(h,psi,L,R,S,selected):
    kL,kR=L[4],R[4]
    w=tuple(R[i]-Q(kR,h[4])*h[i] if i in pf.E else Q(0) for i in range(11))
    P=lc.operator(pf.screen(pf.move(psi,h,-1,True),True),True,w,kL,kR)
    count=0
    for j in selected:
        assert j.bit_count()%2==0
        x=lc.sigma(P,{j:1})
        z=pf.move(sf.to_state({j:1},kR),R,1,False)
        y=pf.screen(pf.move(mix(z,psi,h,L,R),L,-1,True),True)
        y=sf.coordinates(y,True,kL)
        target=s.add((coeff(kL,kR),x))
        assert y==target,(S,j,y,target)
        count+=bool(y)
    return count


if __name__=="__main__":
    for ori in (0,1):
        for a in (0,1,2,3):
            h,slots,_=hc.row(0,ori,a)
            i=9-ori
            u=tuple(Q(h[i][j],h[i][4]) if j<4 else Q(0) for j in range(11))
            w=(1,2,-1,3,0,0,0,0,0,0,0)
            H,L,R=lc.setup(Q(2),Q(2+h[i][4]),w,u)
            assert H==h[i]+(0,)*6
            active=compare(H,slots[i][1],L,R,(ori,a),[j for j in range(256) if j.bit_count()%2==0])
            print("A12 strict charged gravitino",ori,a,"nonzero incoming bosonic basis columns",active,flush=True)

