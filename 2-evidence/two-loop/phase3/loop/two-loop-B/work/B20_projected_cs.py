"""Projected A5 versus ambient strict versus plane, on the same raw four-graviton CFF sector."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations
import argparse
import json
from B20_cs_volume import WORK,mono,gram_table,tangential,denominator,moment
from B20_projectors import record


def complement_terms():
    u,v,w,x,y,t=[mono(i) for i in range(6)]
    kb=u+x*x;lb=v+y*y;zb=w+x*y
    det=kb*lb-zb**2
    gram=u*v-w*w
    a=kb+t*x;b=lb-t*y
    n=det+t*((lb+zb)*x-(kb+zb)*y)
    # A CS index is barred. The full loop squares in a Maxwell mark can also
    # see the continued derivative complement, of formal dimension tau=-2eps.
    # The following coefficients are 2*d/dtau of the complementary moments.
    same=[((1,0,0),2*(3360*det*a+560*t**2*gram)),
          ((2,0,0),4*1680*det)]
    different=[((1,0,0),1120*(3*n*b+t**2*gram)),((0,1,0),1120*(3*n*a+t**2*gram)),
               ((0,0,2),4*1680*n)]
    return same,different


def marked_integral(components,distinct,bank):
    packet=defaultdict(Q)
    for add,poly in components:
        den={t:denominator(distinct,20-t) for t in {row[-1] for row in poly}}
        for (u,v,w,i,j,t),val in poly.items():
            for abc,ix,iy,s in den[t]:
                for first,m in tangential(i+ix,j+iy):
                    for bc,(barred,_) in bank[u,v,w].items():
                        cov=tuple(a+b+c for a,b,c in zip(first,bc,add))
                        packet[abc+cov]+=val*s*m*barred
    reduced=[(k,n) for k,n in packet.items() if n]
    return sum((v*moment(*k) for k,v in reduced),Q()),len(reduced)


def direct_lift(k,l,p,extra):
    # Barred k,l,p have just three active components. Each CS blade uses eight
    # other barred spectator axes. Complementary axes can occur between Maxwell marks.
    dot=lambda a,b:sum(x*y for x,y in zip(a,b))
    def shift(a,b,m):return tuple(x+m*y for x,y in zip(a,b))
    def cross(a,b):return tuple(a[(i+1)%3]*b[(i+2)%3]-a[(i+2)%3]*b[(i+1)%3] for i in range(3))
    kb=k[:3];lb=l[:3];pb=p[:3];assert not any(p[3:]) and len(p)==3+extra
    rightk=shift(k,p,1);rightl=shift(l,p,-1)
    n=cross(kb,lb)+(0,)*extra;m=cross(rightk[:3],rightl[:3])+(0,)*extra
    mark=lambda a,k,q:tuple(dot(k,q)*x-y*dot(q,a) for x,y in zip(a,k))
    a=dot(k,rightk);b=dot(l,rightl)
    expected=((1680*a*a*dot(n,n)+560*dot(k,k)*dot(n,p)**2),
              560*(3*a*b*dot(m,n)+(a+b)*dot(n,p)**2))
    # All 560 assignments of two spectator indices to the carrier and three
    # to a second blade. The third blade receives the remaining three. Sum
    # all three carrier positions in each placement.
    v=[0,0]
    for f in combinations(range(8),2):
        for _ in combinations(set(range(8))-set(f),3):
            v[0]+=dot(n,mark(mark(n,k,rightk),rightk,k))+2*dot(n,n)*a*a
            v[1]+=dot(m,mark(n,k,rightk))*b+dot(m,mark(n,l,rightl))*a+dot(m,n)*a*b
    assert tuple(v)==expected
    return v


def compute():
    bank=gram_table();p=tuple((1,2,-1))
    probes=[]
    for k,l in [((3,-2,1),(1,-1,2)),((2,3,1),(1,-3,3))]:
        for kh,lh in [((),()),((2,),(3,)),((2,1),(-1,3)),((2,1,-3,2),(-1,3,1,0))]:
            extra=len(kh)
            probes.append([extra,*direct_lift(k+kh,l+lh,p+(0,)*extra,extra)])
    # Independent derivative: each Maxwell factor is at most quadratic in U,V.
    # Zero-at-tau-zero values are the integer-rank finite differences of the
    # quadratic Wishart moments. Check at two covariance choices including mixed flow.
    checks=[]
    for a,b,c in [(2,3,1),(5,2,-1)]:
        for fun,want in [(lambda n:n*a,2*a),(lambda n:n*b,2*b),
                         (lambda n:n*(n+2)*a*a,4*a*a),
                         (lambda n:n*n*a*b+2*n*c*c,4*c*c)]:
            got=-3*fun(0)+4*fun(1)-fun(2);assert got==want;checks.append(got)
    same,diff=complement_terms()
    v,n=marked_integral(same,False,bank);w,m=marked_integral(diff,True,bank)
    known=json.loads((WORK/'B20-cs-volume.json').read_bytes())
    ap=[Q(known['same_edge'][1]),Q(known['different_edges'][1]),Q(known['weighted_total'][1])]
    am=[v,w,-(v+w)/2]
    mp=[x-y for x,y in zip(ap,am)]
    assert mp[2]==-(mp[0]+mp[1])/2 and am[2] and mp[2]
    return dict(placements=['same edge','different edges','six plus six with -1/12'],
       finite_ambient_minus_plane=list(map(str,ap)),finite_ambient_minus_projected=list(map(str,am)),
       finite_projected_minus_plane=list(map(str,mp)),units='pi*(p^2)^10 times the two TT volume marks and the stripped CJS factors of A5',
       ordinary_poles=[known[k][0] for k in ('same_edge','different_edges','weighted_total')],
       integer_complement_exterior_checks=probes,integer_rank_Wishart_controls=checks,nonzero_covariance_packets=[n,m],
       rule='A5 bars every coordinate CS index. Maxwell carries the full field metric and the full derivative momentum. In the common frame only strict barred CS Gram factors see exactly ten directions perpendicular to p; the derivative complement has dimension -2 epsilon. Longitudinal form propagator contributions vanish by each adjacent exterior vertex.')


if __name__=='__main__':
    cmd=argparse.ArgumentParser();cmd.add_argument('--verify',action='store_true');arg=cmd.parse_args()
    z=compute();record('B20-projected-cs',z,arg.verify);print(z['finite_ambient_minus_projected'],z['finite_projected_minus_plane'])

