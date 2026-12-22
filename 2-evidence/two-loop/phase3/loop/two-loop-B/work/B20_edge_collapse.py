"""Exact Schwinger-edge collapse in both regulators, including noncentral and mixed normal tensors."""
import argparse
from fractions import Fraction as Q
from math import comb,factorial,prod
from B20_conditional import simultaneous
from B20_projectors import record


def gaussian(s,m,k):
    if s<0:return Q()
    return sum(Q(factorial(s),factorial(s-2*j)*factorial(j)*2**j)*k**j*m**(s-2*j)
               for j in range(s//2+1))


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def times(K,v):
    a,b,c=K
    return a*v[0]+b*v[1],b*v[0]+c*v[1]


def derivative_at_zero(values):
    # Interpolate the polynomial in a covariance displacement. The coefficient
    # of s in binomial(s,k) is (-1)^(k-1)/k for k>0.
    level=values;result=Q()
    for k in range(1,len(values)):
        level=[b-a for a,b in zip(level,level[1:])]
        result+=Q((-1)**(k-1),k)*level[0]
    return result


def case(K,v,eps):
    cov=times(K,v);q2=dot(v,cov);dK=(-2*cov[0]**2,-2*cov[0]*cov[1],-2*cov[1]**2)
    t=(Q(-2,3),Q(5,4));mn=(Q(3,4),Q(-2,5));qmean=dot(v,mn)+Q(7,5)
    cross=dot(t,cov);var=dot(t,times(K,t));tm=dot(t,mn)
    scalar_logprime=-(11-2*eps)*q2-qmean*qmean
    checks=[]
    for name,r in [('plane',2-2*eps),('ambient',Q(2))]:
        vals=simultaneous(*K,r,5)
        banks=[simultaneous(*(a+l*b for a,b in zip(K,dK)),r,4) for l in range(5)]
        count=0
        for idx in banks[0]:
            i,j,k=idx;h=i+j+k;mode=vals[idx]
            dn=derivative_at_zero([b[idx] for b in banks[:h+1]])
            norm=v[0]**2*vals[i+1,j,k]+2*v[0]*v[1]*vals[i,j,k+1]+v[1]**2*vals[i,j+1,k]
            for s in range(6):
                g=gaussian(s,tm,var)
                response=2*qmean*s*cross*gaussian(s-1,tm,var)+s*(s-1)*cross**2*gaussian(s-2,tm,var)
                direct=mode*((qmean*qmean+9*q2)*g+response)+norm*g
                schwinger=scalar_logprime*mode*g+dn*g-mode*response
                expected=Q() if name=='plane' else 2*eps*q2*mode*g
                assert direct+schwinger==expected,(name,idx,s,direct+schwinger,expected)
                count+=1
        checks.append(count)
    return checks


def compute():
    ledger=[]
    for K in [(Q(2),Q(-1),Q(3)),(Q(3),Q(1,2),Q(5,2))]:
        for v in [(1,0),(0,1),(1,1),(-1,1)]:
            for eps in (Q(),Q(1,8),Q(-1,5)):
                counts=case(K,v,eps)
                ledger.append([list(map(str,K)),v,str(eps),counts])
    return dict(plane_equalities=sum(x[-1][0] for x in ledger),
       ambient_contact_equalities=sum(x[-1][1] for x in ledger),
       tests=ledger,
       plane='G_P[p_e^2 F]+d_e G_P[F]=0',
       ambient='G_A[p_e^2 F]+d_e G_A[F]=epsilon*(v_e^T A^-1 v_e)*G_A[F]',
       tests_in_each_case='all normal Gram monomials of degree <=4 times powers 0..5 of a noncentral tangential component.')


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');arg=p.parse_args()
    z=compute()
    # JSON round trip normalizes routing tuples to lists.
    import json
    record('B20-edge-collapse',json.loads(json.dumps(z)),arg.verify)
    print(z['plane_equalities'],z['ambient_contact_equalities'])

