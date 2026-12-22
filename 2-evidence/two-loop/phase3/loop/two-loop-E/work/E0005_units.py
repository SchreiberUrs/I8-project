"""Fix common C0004 units using complete BRST descent tests at the fibre.

All assertions are rational identities cleared to small integers. Each of
the 15 horizontal one-slots, 105 two-slots, and 11 momenta is tested.
"""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations
from math import lcm,prod
import json
import numpy as np
from E0004_barred import Wof
from E0004_plucker import three_form
from E0005_jets import JetFrame,AX,PAIRS,SIG,G,C,mat
from E0005_sectors import ROWS

B0=F(-1,4)
BDD=F(-1,336)
BN=F(1,168)
BX=F(-1,168)
R0=F(-1,32)
R1=F(-1,16)


def combine(terms):
    denom=lcm(*(F(q).denominator for q,v in terms))
    return sum(int(q*denom)*v for q,v in terms)


def fields(K):
    a=np.zeros((32,32),dtype=np.int64)
    v=[np.zeros((32,32),dtype=np.int64) for _ in AX]
    for tri,x in K.items():
        if not x: continue
        a+=int(x)*prod(SIG[i] for i in tri)*mat(tri)@C
        for j,k in enumerate(tri):
            uv=tri[:j]+tri[j+1:]
            v[k]+=int(x)*(-1)**j*prod(SIG[i] for i in uv)*mat(uv)
    return a,v


def audit(f):
    dbar=[2*int((f.ml*p).sum()) for p in f.P]
    norm=np.asarray([f.l@C@g for g in G])
    for i in AX:
        for k in AX:
            acc=int(-f.l@f.cg[i]@f.v0[k]-f.l@f.cg[k]@f.v0[i])
            assert B0*acc==(SIG[i] if i==k else 0)
    first=None; second=None
    for s,P in enumerate(f.pd):
        spin=sum((int(P[i,j])*mat((i,j)) for i,j in PAIRS if P[i,j]),np.zeros((32,32),dtype=np.int64))
        for k in AX:
            sv=2*f.eta*G[k]@spin@f.l-dbar[s]*f.v0[k]*f.Vunit
            pieces=[(B0/(f.eta*f.Vunit),sv),(-2*BDD,f.A[s]@f.cg[k]@f.l),(BN,f.N1[s,k])]
            assert not combine(pieces).any()
            if first is None:
                for i in range(32):
                    vals=[q*int(v[i]) for q,v in pieces]
                    if all(vals):
                        first=dict(r=s,momentum=k,spin=i,terms=list(map(str,vals)))
                        break
        w=np.asarray(Wof(f.l.tolist(),f.mb.tolist(),f.P[s].tolist()),dtype=np.int64)
        ds=2*f.eta*f.P[s]-dbar[s]*f.mb
        assert not (f.ml@combine([(R0/f.eta,ds),(R1/f.Runit,w@norm.T)])).any()
    for s,t in combinations(range(15),2):
        K=defaultdict(int)
        for (key,fi),v in three_form(f.pd[s].tolist(),f.pd[t].tolist()).items():
            K[key]+=int(v)*f.five[fi]
        a,n=fields(K)
        B=f.b2_matrices(s,t)
        da=4*f.eta*a-2*f.Aunit*(dbar[s]*f.A[t]-dbar[t]*f.A[s])
        terms=[(BDD/(f.eta*f.Aunit),da),(BX/(2*f.Bunit),B-B.T)]
        assert not combine(terms).any()
        if second is None:
            for i,j in combinations(range(32),2):
                vals=[q*int(v[i,j]) for q,v in terms]
                if all(vals):
                    second=dict(r=[s,t],spin=[i,j],terms=list(map(str,vals)))
                    break
        for k in AX:
            dn=4*f.eta*n[k]@f.l-2*f.Nunit*(dbar[s]*f.N1[t,k]-dbar[t]*f.N1[s,k])
            assert not combine([(BN/(f.eta*f.Nunit),dn),(-BX/f.Bunit,B.T@f.cg[k]@f.l)]).any()
            assert not int((B*f.cg[k]).sum())
    assert first and second
    return dict(b0_bracket="k.S.k/2",full_r1_spinor_identities=15*11,
                full_r2_DD_matrices=105,full_r2_N_identities=105*11,
                R1_shift_checks=15,live_r1=first,live_r2=second,
                common_units=list(map(str,[B0,BDD,BN,BX,R0,R1])),clifford_sign=-1)


def weight(row,derivative_scale):
    (v,d,n,x),r0=ROWS[row]
    return (B0**v*BDD**d*(BN/derivative_scale)**n*(BX/derivative_scale)**x
            *R0**r0*R1**(8-r0)*(-1)**(2-n-x))


if __name__=="__main__":
    print(json.dumps(audit(JetFrame()),indent=2))
