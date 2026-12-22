"""Rational common-background normal recoils realizing any allowed first derivative."""
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
from random import Random
import argparse
import json
from B18_flags import WORK,publish
from B18_geometry import reduce_rows

DUAL=(5,6,7,8,9,0,1,2,3,4,10)
ZERO=(0,)*11
def dot(a,b):return sum(x*b[i] for x,i in zip(a,DUAL))
def add(*vs):return tuple(map(sum,zip(*vs)))
def mult(k,v):return tuple(k*x for x in v)
def unit(i):return tuple(int(j==i) for j in range(11))
def sumcuts(ps):
    n=len(ps)
    cuts={0:ZERO}
    for i,p in enumerate(ps[:-1]):
        cuts.update({k|(1<<i):add(v,p) for k,v in list(cuts.items())})
    return [dot(v,v) for k,v in cuts.items() if 2<=k.bit_count()<=n-2]


def centre(n):
    if n==9:
        fix=json.loads((WORK.parents[1]/'two-loop-A/work/A0021-pauli-volume.json').read_bytes())['fixture']
        ps=[tuple(v) for v in fix['momenta']]
        assert not any(add(*ps)) and len(reduce_rows(ps[:4]))==4 and all(sumcuts(ps))
        return ps
    rng=Random(270+n)
    for _ in range(1000):
        lam=[(1,k) for k in range(1,n-1)]+[(1,0),(0,1)]
        til=[(rng.randint(-9,9),rng.randint(-9,9)) for _ in range(n-2)]
        til += [tuple(-sum(lam[i][x]*til[i][y] for i in range(n-2)) for y in range(2)) for x in range(2)]
        ps=[(a*x,a*y,0,0,0,b*y,-b*x,0,0,0,0) for (a,b),(x,y) in zip(lam,til)]
        if len(reduce_rows(ps[:4]))==4 and all(sumcuts(ps)):return ps
    raise ValueError(n)


def lift(ps,bs,t):
    def nullcurve(p,b):
        r=next(unit(i) for i in (0,1,5,6) if dot(p,unit(i)))
        return add(p,mult(t,b),mult(-t*t*Q(dot(b,b),2*dot(p,r)),r))
    result=[nullcurve(p,b) for p,b in zip(ps[:-2],bs[:-2])]
    K=mult(-1,add(*result));v=nullcurve(ps[-2],bs[-2])
    p=mult(Q(dot(K,K),2*dot(K,v)),v)
    return result+[p,add(K,mult(-1,p))]


def receipt():
    out=[];rng=Random(190019)
    # A nondegenerate three-space inside the tangent-eight complement of the hard four-plane.
    axes=[add(unit(2),unit(7)),add(unit(3),unit(8)),add(unit(2),mult(-1,unit(7)))]
    for n in range(6,10):
        ps=centre(n)
        for q in range(1,min(3,n-5)+1):
            while True:
                rs=[[rng.randint(-3,3) for _ in range(q)] for i in range(n-5)]
                if len(reduce_rows(rs))==q:break
            soft=[add(*(mult(x,v) for x,v in zip(row,axes))) for row in rs]
            bs=[ZERO]*4+soft+[mult(-1,add(*soft))]
            assert not any(add(*bs))
            # Fractions implement dual numbers by differentiation of the closed formula:
            # K' and v' are transverse at zero, so (K^2/(2K.v))'=0.
            K=add(ps[-2],ps[-1]);Kp=add(bs[-2],bs[-1])
            assert not dot(K,Kp) and not (dot(Kp,ps[-2])+dot(K,bs[-2]))
            assert lift(ps,bs,Q())==ps
            tests=[]
            for z in (Q(1,113),Q(-2,131),Q(3,137),Q(4,149)):
                w=lift(ps,bs,z);m=sumcuts(w)
                assert all(m) and not any(add(*w)) and all(not dot(p,p) for p in w)
                assert w[:4]==ps[:4] and len(reduce_rows(w))==4+q
                tests.append([str(z),len(m),str(min(map(abs,m)))])
            out.append({'n':n,'extra_rank':q,'hard_four_preserved':True,'normal_coefficients':rs,'four_rational_sites':tests})
    return {'checks':out,'proper_channel_tests':sum(sum(v[1] for v in r['four_rational_sites']) for r in out)}


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');a=p.parse_args()
    v=receipt();publish('B19-curves.json',v,a.verify)
    print(len(v['checks']),v['proper_channel_tests'])
