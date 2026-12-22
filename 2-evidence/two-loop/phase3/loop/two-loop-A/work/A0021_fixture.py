"""Physical nine-wave 5H,4psi support fixture with the A20 worst normal weights."""
from functools import reduce
from itertools import combinations
from math import gcd
from random import Random
import physical_gravitino_cut
import numpy as np
from flint import fmpq_mat
from A0012_physical_kernels import free,G,pauli_templates,dC

dual=tuple(G['dual'](i) for i in range(11));eta=np.eye(11,dtype=np.int64)[list(dual)]
def dot(a,b):return int(a@eta@b)
def mom():
    lam=[(1,1),(1,-1),(1,2),(1,-2),(2,1),(2,-1),(1,3),(1,0),(0,1)]
    for seed in range(20,300):
        rng=Random(seed);tt=[(rng.randint(-5,5),rng.randint(-5,5)) for i in range(7)]
        tt.extend([tuple(-sum(lam[i][a]*tt[i][b] for i in range(7)) for b in (0,1)) for a in (0,1)])
        ps=[np.array([a*x,a*y,0,0,0,b*y,-b*x,0,0,0,0],dtype=np.int64) for (a,b),(x,y) in zip(lam,tt)]
        if any(not np.any(p) for p in ps):continue
        assert not np.any(sum(ps)) and all(not dot(p,p) for p in ps)
        tests=[dot(v,v) for sz in range(2,5) for t in combinations(ps,sz) for v in [sum(t)]]
        if all(tests) and fmpq_mat([list(map(int,p)) for p in ps]).rank()==4:return seed,ps,tests
    raise AssertionError('could not build a regular chart')

def mom8():
    for seed in range(11,300):
        rnd=Random(seed)
        def null():
            a=[rnd.randint(-2,2) for _ in range(3)]+[1];b=[rnd.randint(-2,2) for _ in range(3)]
            b.append(-sum(i*j for i,j in zip(a,b)))
            return np.array(a+[0]+b+[0,0],dtype=np.int64)
        ps=[null() for i in range(7)];K=-sum(ps);r=null();v=2*dot(K,r);w=dot(K,K)
        if not v or not w:continue
        div=gcd(v,w);a=v//div;b=w//div
        if abs(a)>12:continue
        ps=[a*p for p in ps]+[b*r,a*K-b*r]
        tests=[dot(q,q) for n in range(2,5) for s in combinations(ps,n) for q in [sum(s)]]
        if all(tests) and fmpq_mat([i.tolist() for i in ps]).rank()==8:
            assert not np.any(sum(ps)) and all(not dot(p,p) for p in ps)
            return seed,ps,tests
    raise ArithmeticError('rank-eight site unavailable')
def waves(seed=0,rank=4):
    site,ps,tests=(mom8 if rank==8 else mom)();_,gam,_,_=free();U=np.eye(11,dtype=np.int64);u,v,z=U[4],U[9],U[10]
    hs=[np.outer(u,u)]*2+[np.outer(v,v)]*2+[np.outer(u,v)+np.outer(v,u)-2*np.outer(z,z)]
    assert all(not np.any(h@eta@p) and np.trace(h@eta)==0 for h,p in zip(hs,ps))
    rng=Random(987+seed)
    def sl(p):return sum((g*int(t) for g,t in zip(gam,p) if t),start=gam[0]*0)
    a=[U[2]+U[3],U[7]-U[8],U[2]+2*U[3],U[7]+2*U[8]]
    if rank==8:
        a=[]
        for i,p in enumerate(ps[5:]):
            off=0 if i%2==0 else 5
            q=p[5-off:9-off]
            bs=[int(q[k])*U[off+j]-int(q[j])*U[off+k] for j,k in combinations(range(4),2) if q[j] or q[k]]
            b=next((x for x in bs if np.any(x) and not np.array_equal(x,p)),None);assert b is not None
            a.append(b)
    spin=[];parts=[]
    for p,b in zip(ps[5:],a):
        chi0=np.array([rng.randint(-2,2) if i&16 else 0 for i in range(32)],dtype=np.int64)
        chi=sl(p)@(sl(b)@chi0);div=reduce(gcd,map(int,chi),0);assert div
        chi=chi//abs(div);assert not np.any(sl(p)@chi) and not np.any(sl(b)@chi)
        assert not dot(p,b) and not dot(b,b) and not np.any(chi[:16])
        spin.append(np.outer(b,chi).reshape(-1));parts.append((b.tolist(),chi.tolist()))
    return dict(tangent_rank=rank,momenta=[p.tolist() for p in ps],momentum_seed=site,proper_mass_checks=len(tests),minimum_absolute_mass=min(map(abs,tests)),
        spin_seed=seed,vector_spinors=parts,twice_normal_weights=[4,4,-4,-4,0,-1,-1,-1,-1]),ps,hs,spin
def sources(spin,n):
    P=pauli_templates()[0]
    f={(i,j):P@np.kron(spin[i],spin[j]) for i,j in combinations(range(4),2)}
    C=free()[0];der=dC(n)
    c={k:der.T@x for k,x in f.items()}
    out={}
    for (i,j),(k,l) in combinations(c.keys(),2):
        if len({i,j,k,l})<4:continue
        x=c[i,j];y=c[k,l];w=sum(int(a)*int(b) for a,b in zip(x,C@y));out[i,j,k,l]=w
    return out

