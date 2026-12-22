"""Low-grade angular descent controls with all ambient CJS components."""
from fractions import Fraction as Q
from itertools import combinations
from math import comb
from pathlib import Path
from time import process_time
import argparse
import json
import numpy as np
from B14_four_vacua import clifford

ROOT=Path(__file__).resolve().parent


def metric_test(p,G):
    n=len(p);p2=int(p@G@p);flat=G@p;I=np.eye(n,dtype=np.int64)
    P=p2*I-np.outer(p,flat)
    gt=P@G
    for i in range(n):
        for j in range(i,n):
            h=np.zeros((n,n),dtype=np.int64);h[i,j]=h[j,i]=1
            hp=h@flat;th=int(np.trace(G@h));dph=int(flat@hp)
            E=p2*h-np.outer(p,hp)-np.outer(hp,p)+np.outer(p,p)*th-G*(p2*th-dph)
            hT=P@h@P.T
            assert not (flat@E).any()
            # h_T = [E - P_T g^{-1} tr(E)/(D-2)]/p^2.
            assert np.array_equal((n-2)*hT,(n-2)*p2*E-gt*np.trace(G@E))
    return n*(n+1)//2


def form_test(p,G):
    n=len(p);pc=G@p;p2=int(pc@p);triples=list(combinations(range(n),3))
    def ext(v,z):
        a={}
        for I,b in z.items():
            for i,x in enumerate(v):
                if x and i not in I:
                    J=tuple(sorted((*I,i)));a[J]=a.get(J,0)+int(x)*b*(-1)**sum(j<i for j in I)
        return {k:v for k,v in a.items() if v}
    def intr(v,z):
        a={}
        for I,b in z.items():
            for j,i in enumerate(I):
                K=I[:j]+I[j+1:];a[K]=a.get(K,0)+int(v[i])*b*(-1)**j
        return {k:v for k,v in a.items() if v}
    for t in triples:
        C={t:1}
        E=intr(p,ext(pc,C))
        gauge=ext(pc,intr(p,C))
        assert all(E.get(j,0)+gauge.get(j,0)==p2*(j==t) for j in triples)
    return len(triples)


def spin_test(p,G):
    n=len(p);p2=int(p@G@p);pc=G@p
    low=clifford()+[np.diag([(-1)**i.bit_count() for i in range(32)]).astype(np.int64)]
    up=[sum((int(G[j,i])*low[i] for i in range(n)),np.zeros_like(low[0])) for j in range(n)]
    identity=np.eye(32,dtype=np.int64)
    slash=sum((int(i)*a for i,a in zip(p,low)),np.zeros_like(identity))
    assert np.array_equal(slash@slash,p2*identity)
    for col in range(n):
        # E^i_j in Gamma^{i nu rho} p_nu psi_rho, for an independent vector-spinor psi^j.
        E=[up[i]@slash@low[col]-p[i]*low[col]+int(i==col)*slash-pc[col]*up[i] for i in range(n)]
        assert not sum((int(pc[i])*E[i] for i in range(n)),np.zeros_like(identity)).any()
        # Z = slash(p) E / p^2. Reconstruct the transverse field as
        # Z^i - gamma_T^i (gamma.Z)/(D-2). Test the denominator-cleared identity.
        Z=[slash@e for e in E]
        tr=sum((low[i]@Z[i] for i in range(n)),np.zeros_like(identity))
        for i in range(n):
            l=(n-2)*p2*Z[i]-(p2*up[i]-p[i]*slash)@tr
            r=(n-2)*p2*(p2*int(i==col)-p[i]*pc[col])*identity
            assert np.array_equal(l,r)
    return 32*n


def depth_bounds():
    rows=[]
    for D in (9,11):
        for n in (3,4):
            b=n-1
            # With no zero leg, the dependent-column locus has codimension >=D-b+1.
            # Before comparison use length at most n for the local raw stationary tensor.
            dep=D-b+1-n
            origin=D*b-4*n
            partial=[]
            for z in range(1,n-1):
                left=n-z
                # Two remaining null quadrics may coincide by conservation.
                partial.append((D-4)*z-int(left==2))
            soft=min(partial+[origin])
            assert dep>=2 and soft>=2
            rows.append({'dimension':D,'fields':n,'dependent_nonzero_min_depth':dep,
                         'partial_zero_min_depth':min(partial),'origin_min_depth':origin,
                         'maximum_span_plus_radical':2*b})
    return rows


def certificate():
    t=process_time();n=11;I=np.eye(n,dtype=np.int64)
    G=I[[5,6,7,8,9,0,1,2,3,4,10]]
    tests=[]
    for p in (np.array([1,1,0,0,0,2,0,-1,0,0,1]),np.array([1,0,-1,0,0,1,0,1,0,0,2])):
        assert p@G@p
        tests.append({'p_squared':int(p@G@p),'metric_basis':metric_test(p,G),'three_form_basis':form_test(p,G),
                      'vector_spinor_basis':spin_test(p,G)})
    # In one quadratic kernel there are <=6 ordinary bosonic indices plus at most one
    # repeated-vector slot on a volume; for two fermions <=2 vector indices plus
    # one on each alternating gamma/volume. Powers of the same p in one blade vanish.
    bo=(20-(6+1)+1)//2
    fe=(19-(2+1+1)+1)//2
    assert bo>=7 and fe>=8
    four=json.loads((ROOT/'B14-symmetric-parents.json').read_bytes())['four_point_check']
    return {'quadratic_clearing_power_boson':bo,'quadratic_clearing_power_fermion':fe,
            'maximum_denominator_two_gauge_projectors':4,'maximum_denominator_one_gauge_one_inverse':4,
            'kinetic_projector_tests':tests,'conserved_small_strata':depth_bounds(),
            'four_point_Q_ranks':four['conserved_creation_ranks'],'four_point_Q_minor':four['conserved_32_square_integer_minor'],
            'CPU_seconds':round(process_time()-t,4)}


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');a=p.parse_args()
    z=certificate();path=ROOT/'B15-low-stationary.json'
    if a.verify:
        expected=json.loads(path.read_bytes())
        assert {k:v for k,v in expected.items() if k!='CPU_seconds'}=={k:v for k,v in z.items() if k!='CPU_seconds'}
        print('Quadratic Euler inverses, low-stratum depth and conserved Ward minor verified.',flush=True)
    else:
        path.write_bytes((json.dumps(z,sort_keys=True,indent=2)+'\n').encode());print(json.dumps(z),flush=True)
