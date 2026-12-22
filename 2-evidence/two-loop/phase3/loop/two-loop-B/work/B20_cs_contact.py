"""A second evaluation of the CJS finite contact using marked Schwinger derivatives of log U."""
import argparse
from collections import defaultdict
from functools import cache
from fractions import Fraction as Q
from itertools import product
from math import comb,factorial,prod
from B20_cs_volume import WORK,denominator,tangential,lift,master
from B20_projectors import record
from A0005_form_theta import ns,nd
import json


def log_derivatives():
    # An index of Delta U records powers of the Schwinger displacements z
    # followed by the powers of the original alpha, beta and gamma parameters.
    delta=defaultdict(int)
    for i in range(3):
        for j in range(3):
            if i==j:continue
            z=[0]*6;z[i]=1;z[3+j]=1;delta[tuple(z)]+=1
        for j in range(i):
            z=[0]*6;z[i]=z[j]=1;delta[tuple(z)]+=1
    table=defaultdict(lambda:defaultdict(Q));power={(0,)*6:1}
    for order in range(1,5):
        nxt=defaultdict(int)
        for u,c in power.items():
            for v,m in delta.items():
                idx=tuple(a+b for a,b in zip(u,v))
                if sum(idx[:3])<=4:nxt[idx]+=c*m
        for a,number in nxt.items():
            n=a[:3];key=(*a[3:],order)
            table[n][key]+=Q((-1)**(order+1)*number*prod(factorial(i) for i in n),order)
        power=nxt
    return table


@cache
def integrated_key(a,b,c,i,j,k,x,y,z,order):
    h=i+j+k;d=11+2*(h+order);total=Q()
    for l in range(i+1):
        for m in range(j+1):
            ex=(m+x,l+y,h-l-m+z);base=(a,b,c)
            powers=tuple(s+t for s,t in zip(base,ex))
            assert sum(powers)==d
            total+=comb(i,l)*comb(j,m)*prod(lift(s,t) for s,t in zip(base,ex))*master(d,*powers)
    return Q((-1)**k,2**h)*total


def contact(poly,distinct,log):
    den={n:denominator(distinct,20-n) for n in {key[-1] for key in poly}}
    packets=defaultdict(Q);boundary=0
    for idx,weight in poly.items():
        E=idx[:3];i,j,t=idx[3:]
        for m in product(*(range(n+1) for n in E)):
            if not any(m):continue
            choose=prod(comb(n,h) for n,h in zip(E,m))
            for abcs,ix,iy,v in den[t]:
                base=tuple(s-(n-r) for s,n,r in zip(abcs,E,m))
                if min(base)<=0:
                    # Collapsed chain. U at that boundary is a product. Each
                    # surviving one-loop Gamma factor has half-integer UV shifts.
                    boundary+=1
                    continue
                factor=weight*choose*v
                for cov,num in tangential(i+ix,j+iy):
                    for alpha,coef in log[m].items():
                        packets[base+cov+alpha]+=factor*num*coef
    nonzero=[(key,v) for key,v in packets.items() if v]
    result=sum((v*integrated_key(*key) for key,v in nonzero),Q())
    return result,len(nonzero),boundary


def calculate():
    log=log_derivatives()
    assert log[1,0,0]=={(0,1,0,1):1,(0,0,1,1):1}
    assert log[1,1,0][0,0,0,1]==1
    s,cs,bs=contact(ns,False,log);d,cd,bd=contact(nd,True,log)
    rep=json.loads((WORK/'B20-cs-volume.json').read_bytes())
    assert s==Q(rep['same_edge'][1]) and d==Q(rep['different_edges'][1])
    return dict(same_edge_finite_over_pi=str(s),different_edges_finite_over_pi=str(d),
       weighted_total_over_pi=str(-(s+d)/2),number_of_nonzero_marked_integrals=[cs,cd],
       collapsed_chain_terms_with_no_primitive_pole=[bs,bd],
       formula='Transfer raw scalar numerator powers to derivatives of U^epsilon times the Schwinger measure. The linear term sums all nonempty marked derivatives of log(U). Independent of the normal Wishart computation.')


if __name__=='__main__':
    c=argparse.ArgumentParser();c.add_argument('--verify',action='store_true');args=c.parse_args()
    res=calculate();record('B20-cs-contact',res,args.verify);print(res)

