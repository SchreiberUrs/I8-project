"""Complete stationary bosonic background of the limiting rank-six 5H 2C 2psi product."""
from functools import cache
from itertools import combinations
from fractions import Fraction
from math import gcd,lcm
from random import Random
from hashlib import sha256
from time import perf_counter
import json
from A0022_boson_tree import Packet,dualform,I,deriv,indices
from A0022_compiled_maxwell import wedge3,all_sources
from A0021_fixture import eta,dual,dot
from A0022_mixed_sew import E
from A0012_physical_kernels import free
from A0021_spin_bank import physical
from A0013_angular_transfer import controls
from flint import fmpq,fmpq_mat
import numpy as np
M4=[sum(1<<i for i in z) for z in combinations(range(11),4)];IX={m:i for i,m in enumerate(M4)}
def momenta():
    axes=(0,1,3);pos=np.array(axes);neg=np.array([dual[i] for i in axes])
    for seed in range(10,3000):
        rng=Random(seed)
        def null():
            a=[rng.randint(-2,2),rng.randint(-2,2),1];b=[rng.randint(-2,2),rng.randint(-2,2)];b.append(-sum(i*j for i,j in zip(a,b)))
            p=0*E[0];p[pos]=a;p[neg]=b;return p
        ps=[null() for i in range(7)];K=-sum(ps);v=null();s=2*dot(K,v);t=dot(K,K)
        if not s or not t:continue
        g=gcd(s,t);a=s//g;b=t//g
        if abs(a)>10:continue
        ps=[a*p for p in ps]+[b*v,a*K-b*v]
        non=[dot(z,z) for h in range(2,5) for sub in combinations(ps,h) for z in [sum(sub)]]
        if all(non) and fmpq_mat([q.tolist() for q in ps]).rank()==6:
            assert not np.any(sum(ps)) and all(dot(p,p)==0 for p in ps);return ps,seed,non
    raise ValueError('regular rank-six point not found')
def swap_spin(T):
    _,g,_,_=free();a=E[4]-E[9];G=(g[4]-g[9]).toarray()
    # Pin reflection exchanges the two Witt axes, leaving all tangent vectors fixed.
    V=np.eye(11,dtype=np.int64)+np.outer(a,a)@eta
    return np.kron(V,G)@T
def spinwaves(ps):
    _,g,_,_=free();rng=Random(2311);ans=[]
    for j,(p,normal,side) in enumerate(zip(ps,(-1,1),(1,-1))):
        t=next(z for z in E if dot(p,z));T,ix,_=physical(p,t)
        if normal==1:T=swap_spin(T)
        def wt(i,k):v,s=divmod(int(i),32);return 2*(int(v==k)-int(v==dual[k]))+1-2*((s>>k)&1)
        cols=[a for a in range(T.shape[1]) if all(wt(i,2)==side for i in np.flatnonzero(T[:,a]))]
        assert cols
        v=T[:,cols]@np.array([rng.randint(-2,2) for a in cols]);v=v//gcd(*map(int,v))
        V=v.reshape(11,32);S=sum((int(a)*h for h,a in zip(g,p) if a),start=0*g[0])
        assert not np.any(np.stack([S@t for t in V])) and not np.any(sum(g[i]@V[i] for i in range(11)))
        assert not np.any((eta@p)@V) and not np.any((eta@t)@V)
        assert all(wt(i,4)==normal and wt(i,2)==side for i in np.flatnonzero(v));ans.append(v)
    return ans
def site():
    ps,seed,mass=momenta();u,v,z=E[[4,9,10]];H={}
    neutral=np.outer(u,v)+np.outer(v,u)-2*np.outer(z,z)
    hs=[np.outer(u,u),np.outer(v,v),neutral,neutral,neutral]
    for i,h in enumerate(hs):
        assert not np.any(h@eta@ps[i]) and not np.trace(eta@h)
        H[i]=fmpq_mat((eta@h@eta).tolist())
    tf=[]
    for p,a in zip(ps[5:7],(E[2],E[7])):
        a0=next(t for t in E if dot(t,p))
        choice=next(z0 for j in (0,5,1,6,3,8) for z0 in [dot(a0,p)*E[j]-dot(E[j],p)*a0] if np.any(z0) and dot(z0,z0)!=0)
        c=wedge3([v,a,choice]);assert c and not dot(choice,p);tf.append(dualform(c))
    return ps,Packet(ps[:7],H,{5:tf[0],6:tf[1]}),spinwaves(ps[7:]),seed,mass
def density(p):
    t0=perf_counter();src={};digest=sha256();count=[0]*128
    for j,m in enumerate(M4):
        if j%30==0:controls()
        x=all_sources(p,{m:fmpq(1)},127)
        for s,z in x.items():count[s]+=len(z)
        for h,v in x[127].items():src[IX[h],j]=v
    assert all(src.get((b,a),0)==v for (a,b),v in src.items())
    nz=sorted((ij,str(v)) for ij,v in src.items());digest.update(str(nz).encode())
    return src,count,digest.hexdigest(),perf_counter()-t0
def main():
    st=perf_counter();ps,pack,ss,seed,mass=site();mid=perf_counter();d,c,h,t=density(pack)
    assert not pack.F[127] and pack.h[127] and d
    print(json.dumps(dict(rank=6,momentum_seed=seed,momenta=[p.tolist() for p in ps],proper_kinematic_subsets=len(mass),minimum_abs_mass=min(map(abs,mass)),
        external_twice_charges=[[4,0],[-4,0],[0,0],[0,0],[0,0],[-2,2],[-2,-2],[-1,1],[1,-1]],
        physical_spinors=[[[int(i),int(v[i])] for i in np.flatnonzero(v)] for v in ss],all_127_stationary_sources_solved=True,
        current_nonzeros=[[i,len(pack.c[i]),sum(bool(v) for v in pack.h[i].entries())] for i in range(1,128)],
        full_metric_current=pack.value(127)[1],full_flux_components=len(pack.F[127]),Maxwell_density_nonzeros=c,
        full_four_form_density_nonzeros=len(d),full_four_form_density_digest=h,current_and_physical_basis_seconds=mid-st,density_seconds=t,
        seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()
