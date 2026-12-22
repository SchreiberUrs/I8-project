"""Two-normal moments of the complete short self-energy with one remaining shifted massless line."""
import argparse
from fractions import Fraction as F
from functools import cache
from itertools import combinations,combinations_with_replacement
from math import comb,factorial as fac,prod
from B21_common import record,timing,perf_counter
from B21_integrate import SHORT,half_gamma,dfact
from B21_two_switch import periods as spin_periods
from B21_three_periods import DUAL,TAN,dot

@cache
def reduced(h,b):
    n=2*h+b;v=8+h
    beta=fac(v+b)*half_gamma(4+h)/half_gamma(13+2*h+b)
    value=SHORT*(-1)**(v+b)*beta/(2**(h+1)*fac(v)*half_gamma(-4))
    angle=F()
    for j in range((16+n)//2+1):
        i=16+n-2*j
        if i<b:continue
        number=fac(i)//fac(i-b)*dfact(i-b-1)
        angle+=F((-1)**(i+j)*2**i*comb(i+j,i)*number,
                 prod(11+2*t for t in range((n+i)//2)))
    assert value==SHORT*angle/(2*half_gamma(5)),(h,b,value,angle)
    return value

def WickG(a,b):
    if DUAL[a]!=b:return F(0)
    if a in (4,9):return F(3,4)
    if a==10:return F(1,2)
    return F(1)

def moment(ids,p):
    if ids.count(4)-ids.count(9)!=2 or ids.count(2)!=ids.count(7):return F(0)
    m=dot(p,p);out=F()
    for i,j in combinations(range(len(ids)),2):
        if ids[i]!=4 or ids[j]!=4:continue
        rest=[a for q,a in enumerate(ids) if q!=i and q!=j]
        if all(a in TAN for a in rest):
            out+=reduced(1,len(rest))*m**9*prod(p[a] for a in rest)
        if len(rest)==2:
            out+=reduced(2,0)*m**10*WickG(*rest)
    return out

def main(verify):
    tic=perf_counter();p=[2,3,0,5,0,-1,7,0,4,0,0];m=dot(p,p)
    for b in (0,1,2):reduced(1,b)
    assert (reduced(1,0)+reduced(1,1),reduced(1,1))==tuple(spin_periods())
    pinch=sum(moment((4,4,i,DUAL[i]),p)+2*p[DUAL[i]]*moment((4,4,i),p) for i in range(11))+m*moment((4,4),p)
    assert pinch==0,pinch
    z=dict(reduced_moments=[[h,b,str(reduced(h,b))] for h,b in ((1,0),(1,1),(1,2),(2,0))],
           two_switch_crosscheck=list(map(str,spin_periods())),shifted_propagator_pinch=str(pinch),
           method='Expand the remaining massless propagator around infinity and average each Cartesian rank with the 11D sphere. An independent beta integral with alpha=-7/2 and a unit shifted propagator gives the same four projected moments. The insertion of the full (k+p)^2 annihilates the scaleless graph. The four-index projector has one charged normal covariance and a second covariance eta-h0/2.')
    print(record('even-two-mark-periods',z,verify),flush=True)
    timing('even-two-mark-periods',dict(wall_seconds=perf_counter()-tic),verify)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');main(p.parse_args().verify)

