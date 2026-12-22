"""Exact valence trade on a conserved ordinary soft chart, including the local metric contact.

The fixture is the generally covariant twenty-derivative scalar mark
int sqrt(g) D^4(phi1 phi2) D^6(phi3 phi4) phi5, D=-Box, with minimal scalar kinetics.
Its leading soft law is the unmarked external-leg factor used on a closed angular amplitude.
"""
from fractions import Fraction as Q
from itertools import combinations
from math import prod
from pathlib import Path
from random import Random
from time import process_time
import argparse
import json

ROOT=Path(__file__).resolve().parent


def plus(*v):
    return tuple(sum(x) for x in zip(*v))


def scale(k,v):
    return tuple(k*x for x in v)


def dot(v,w):
    return sum(v[i]*w[i+4]+v[i+4]*w[i] for i in range(4))


def nvec(rng):
    # p=(1,x ; -x.y,y) is a rational chart in split dimension eight.
    x=[rng.randint(-3,3) for _ in range(3)]
    y=[rng.randint(-3,3) for _ in range(3)]
    return tuple(map(Q,[1,*x,-sum(a*b for a,b in zip(x,y)),*y]))


def regular(P):
    for n in range(2,len(P)-1):
        for ix in combinations(P,n):
            z=plus(*ix)
            if dot(z,z)==0:return False
    return True


def hard_setup():
    rng=Random(1519)
    while True:
        p=[nvec(rng) for _ in range(3)];w=nvec(rng);q=nvec(rng)
        K=scale(-1,plus(*p))
        if not dot(K,w):continue
        a=scale(dot(K,K)/(2*dot(K,w)),w)
        b=plus(K,scale(-1,a))
        P=p+[a,b]
        # Build another null vector e perpendicular to q in the same Witt chart by matching y.
        z=nvec(rng);v=[Q(1),*z[1:4],0,*q[5:8]]
        v[4]=-sum(v[i]*v[i+4] for i in (1,2,3))
        e=tuple(v)
        if not all(dot(t,q) for t in P) or not regular(P):continue
        if sum(dot(e,t)**2/(2*dot(t,q)) for t in P)==0:continue
        assert all(dot(t,t)==0 for t in (*P,q,e)) and dot(q,e)==0
        return P,q,e


def recoil(P,q,t):
    K=plus(P[3],P[4],scale(-t,q))
    D=2*dot(K,P[3])
    a=scale(dot(K,K)/D,P[3])
    b=plus(K,scale(-1,a))
    hard=P[:3]+[a,b]
    assert all(dot(v,v)==0 for v in hard) and not any(plus(*hard,scale(t,q)))
    return hard,D


def divided(x,y,d):
    return sum(x**j*y**(d-1-j) for j in range(d))


def amplitude(P,q,e,t,gauge=False):
    hard,D=recoil(P,q,t)
    k=scale(t,q)
    h=lambda z:2*dot(k,z)*dot(e,z) if gauge else dot(e,z)**2
    A,B=plus(*hard[:2]),plus(*hard[2:4])
    a,b=dot(A,A),dot(B,B)
    aa,bb=dot(plus(A,k),plus(A,k)),dot(plus(B,k),plus(B,k))
    marked=[aa**4*b**6]*2+[a**4*bb**6]*2+[a**4*b**6]
    ext=sum(h(v)*z/(2*dot(k,v)) for v,z in zip(hard,marked))
    contact=-h(A)*divided(a,aa,4)*b**6-a**4*h(B)*divided(b,bb,6)
    # Clears the denominators in t*A_6 on this two-body recoil.
    den=D**21*prod(dot(v,q)*D for v in hard)
    return ext+contact,contact,den


def certificate():
    t0=process_time();P,q,e=hard_setup()
    A,B=plus(*P[:2]),plus(*P[2:4])
    hard=dot(A,A)**4*dot(B,B)**6
    factor=sum(dot(e,p)**2/(2*dot(p,q)) for p in P)
    _,D0=recoil(P,q,Q(0))
    den0=D0**21*prod(dot(p,q)*D0 for p in P)
    xs=[];ys=[];contacts=[]
    for i in range(1,200):
        t=Q(i,257);p,_=recoil(P,q,t)
        if not regular(p+[scale(t,q)]):continue
        full,contact,den=amplitude(P,q,e,t)
        zero,cg,_=amplitude(P,q,e,t,gauge=True)
        assert zero==0
        xs.append(t);ys.append(den*t*full);contacts.append(contact)
        if len(xs)==64:break
    assert len(xs)==64 and all(contacts)
    # Rational degree bound is <= 54 from the common energy denominators. Use 64 sites.
    weights=[prod(-v/(x-v) for v in xs if v!=x) for x in xs]
    at_zero=sum(w*y for w,y in zip(weights,ys))
    assert at_zero/den0==factor*hard
    # Independent polynomial degree test by divided differences on the same sites.
    differences=ys.copy();degree=0
    for order in range(1,len(xs)):
        differences=[(v-u)/(xs[i+order]-xs[i]) for i,(u,v) in enumerate(zip(differences,differences[1:]))]
        if any(differences):degree=order
    assert degree<=54
    return {'hard_external_momenta':[[str(x) for x in p] for p in P],
            'soft_momentum':[str(x) for x in q],'soft_TT_vector':[str(x) for x in e],
            'hard_five_scalar_contact':str(hard),'leading_soft_factor':str(factor),
            'regular_elementary_six_wave_samples':len(xs),'first_parameter':str(xs[0]),'last_parameter':str(xs[-1]),
            'nonzero_local_S6_metric_contact_at_first_node':str(contacts[0]),
            'cleared_polynomial_degree':degree,'exact_soft_residue':str(at_zero/den0),
            'pure_gauge_cancellations':len(xs),'A19_raw_through_four_ceiling':28+64426+180896455,
            'CPU_seconds':round(process_time()-t0,4)}


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');a=p.parse_args()
    z=certificate();path=ROOT/'B15-soft-trade.json'
    if a.verify:
        old=json.loads(path.read_bytes())
        assert {k:v for k,v in old.items() if k!='CPU_seconds'}=={k:v for k,v in z.items() if k!='CPU_seconds'}
        print('Verified all regular soft nodes, all local gauge cancellations and exact residue.',flush=True)
    else:
        path.write_bytes((json.dumps(z,sort_keys=True,indent=2)+'\n').encode());print(json.dumps(z),flush=True)
