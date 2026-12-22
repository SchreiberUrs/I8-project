"""Original CJS two-CS theta with two Maxwell volume marks, before numerator/edge cancellations."""
from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
from math import comb,factorial,prod
from pathlib import Path
import argparse
import json
import sys

from B20_pauli import radial
from B20_projectors import WORK,record
AW=WORK.parents[1]/'two-loop-A/work'
sys.path.insert(0,str(AW))
from A0005_form_theta import mono,shifted,direct_forms


def marks():
    # The unit external direction is p.  x=k.p, y=l.p.  u,v,w are
    # the Gram entries of the parts perpendicular to p, including all normals.
    u,v,w,x,y,t=[mono(i) for i in range(6)]
    K=u+x*x;L=v+y*y;Z=w+x*y
    gram=u*v-w*w
    delta=K*L-Z*Z
    aa=K+t*x;bb=L-t*y
    nn=delta+t*((L+Z)*x-(K+Z)*y)
    same=1680*delta*aa**2+560*K*t**2*gram
    different=560*(3*aa*bb*nn+(aa+bb)*t**2*gram)
    return same,different


def gram_table():
    # At fixed covariance K use det(I-2KJ)^(-n/2). The first three indices
    # differentiate u,v,w, and the last three count K11,K22,K12.
    d={(1,0,0,1,0,0):2,(0,1,0,0,1,0):2,(0,0,1,0,0,1):2,
       (0,0,2,1,1,0):1,(0,0,2,0,0,2):-1,
       (1,1,0,1,1,0):-4,(1,1,0,0,0,2):4}
    power={(0,)*6:1};mom=defaultdict(lambda:defaultdict(lambda:[Q(),Q()]))
    rising=Q(1);harmonic=Q(0)
    for k in range(5):
        for idx,val in power.items():
            abc=idx[:3];cov=idx[3:]
            base=prod(factorial(n) for n in abc)*val*rising
            entry=mom[abc][cov]
            entry[0]+=base
            entry[1]+=base*harmonic  # 2*d/dn at n=10
        nx=defaultdict(int)
        for a,va in power.items():
            for b,vb in d.items():
                t=tuple(x+y for x,y in zip(a,b))
                if sum(t[:3])<=4:nx[t]+=va*vb
        power=nx
        rising*=Q(5+k,k+1);harmonic+=Q(1,5+k)
    return mom


@cache
def tangential(i,j):
    out=[]
    for h in range(min(i,j)+1):
        if (i-h)%2 or (j-h)%2:continue
        a=(i-h)//2;b=(j-h)//2
        num=factorial(i)*factorial(j)//(factorial(h)*2**(a+b)*factorial(a)*factorial(b))
        out.append(((a,b,h),num))
    return out


@cache
def lift(a,k):
    return factorial(a+k-1)//factorial(a-1)


@cache
def master(d,a,b,c):
    return radial(d,a,b,c)


@cache
def moment(a,b,c,i,j,k):
    h=i+j+k;assert a+b+c==11+h
    total=Q()
    for b0 in range(i+1):
        for a0 in range(j+1):
            c0=h-a0-b0
            total+=comb(i,b0)*comb(j,a0)*lift(a,a0)*lift(b,b0)*lift(c,c0)*master(11+2*h,a+a0,b+b0,c+c0)
    return Q((-1)**k,2**h)*total


def denominator(distinct,n):
    if distinct:
        return [((1-a[0]-b[0],1-a[1]-b[1],1),a[3]+b[3],a[4]+b[4],x*y)
                for r in range(n+1) for a,x in shifted(0,1,r).items()
                for b,y in shifted(1,-1,n-r).items()]
    return [((2-a[0],1,1),a[3],0,x) for a,x in shifted(0,1,n).items()]


def integrate(poly,distinct,table):
    packets=defaultdict(lambda:[Q(),Q()])
    expansions={n:denominator(distinct,20-n) for n in {key[-1] for key in poly}}
    for (u,v,w,i,j,t),src in poly.items():
        for p,ix,iy,number in expansions[t]:
            for a,f in tangential(i+ix,j+iy):
                for b,(m,derivative) in table[u,v,w].items():
                    cov=tuple(x+y for x,y in zip(a,b));data=packets[p+cov]
                    c=number*src*f
                    data[0]+=c*m;data[1]+=c*derivative
    z=[Q(),Q()]
    for key,(ordinary,derivative) in packets.items():
        if ordinary or derivative:
            val=moment(*key);z[0]+=ordinary*val;z[1]+=derivative*val
    return z,len(packets)


def compute():
    # Check the source polynomials against an explicit exterior-state sum.
    sv,dv=marks()
    for k,l,p in [((2,1,-1),(3,-2,2),(0,1,0)),((1,0,3),(-2,1,3),(0,0,1))]:
        dot=lambda a,b:sum(x*y for x,y in zip(a,b))
        x,y=dot(k,p),dot(l,p)
        point=(dot(k,k)-x*x,dot(l,l)-y*y,dot(k,l)-x*y,x,y,1)
        for dis,poly in [(False,sv),(True,dv)]:
            assert sum(c*prod(x**i for x,i in zip(point,idx)) for idx,c in poly.items())==direct_forms(k,l,p,dis)
    table=gram_table()
    assert table[1,0,0][1,0,0]==[10,2]
    assert table[2,0,0][2,0,0]==[120,44]
    # The difference of uv and w^2 is n(n-1)*det(K).
    for cov,sg in [((1,1,0),1),((0,0,2),-1)]:
        assert [a-b for a,b in zip(table[1,1,0][cov],table[0,0,2][cov])]==[sg*90,sg*38]
    one,count1=integrate(sv,False,table)
    two,count2=integrate(dv,True,table)
    old=json.loads((AW/'A0005-form-theta.json').read_bytes())
    assert one[0]==Q(old['same_edge_over_pi'])
    assert two[0]==Q(old['different_edges_over_pi'])
    total=[-(x+y)/2 for x,y in zip(one,two)]
    assert total[0]==Q(old['euclidean_minus_1_over_12_times_sum'])
    assert total[1]
    return dict(same_edge=list(map(str,one)),different_edges=list(map(str,two)),weighted_total=list(map(str,total)),
        gaussian_covariance_packets=[count1,count2],
        columns=['common pole over pi/epsilon','finite ambient minus plane over pi'],
        external_factor='(p^2)^10 times the TT-pair volume contractions in A5',
        combinatorics='Six labelled same-edge and six different-edge placements times -1/12',
        scope='Complete two-CS theta for the two specified scalar F^2 volume marks. Remaining metric tensor structures are separate.',
        regularization='At fixed Schwinger parameters the ambient Wick numerator keeps ten directions perpendicular to the unique external vector p. The plane Gram prescription gives effective dimension ten minus two epsilon in their scalar invariants. Both have the same normalized scalar determinant.')


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--verify',action='store_true');args=parser.parse_args()
    data=compute();record('B20-cs-volume',data,args.verify);print(data,flush=True)
