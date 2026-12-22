"""Global six-particle extreme chiral return of each normalized five-wave seed.
The E return is its sewn pair sum minus the vierbein and spin-connection terms."""
from A0011_mhv_connection import connection,terms,br,Q,T,W,curv
from A0011_quintic_covariant import pair,physical_coeff,np
from A0010_sew import drop,controls
from replay_A0010 import digest
from itertools import combinations
from pathlib import Path
import json
def amplitude(l,t,ref):
    a,b=connection(l,t,ref)
    return sum(terms(l,t,ref).values())-2*a-b
def physical(seed,q,swap):
    a,d=T.m.frame(5,seed);v=(Q(5),Q(-7))
    l=[a[0],tuple(q*h for h in a[0]),*a[1:]];t=[tuple(x-q*y for x,y in zip(d[0],v)),v,*d[1:]]
    h0=physical_coeff(a,d)[1][0];assert h0
    L=T.four(t,l) if swap else T.four(l,t);I=np.eye(12,dtype=int).astype(object)
    vals=[]
    for neg in ((2,3),(2,4),(3,5)):
        rows=I[[2*i+int((i in neg)!=swap) for i in range(6)]]
        z,R=drop(rows,rows@T.little(6)@L.T,4);assert z
        val=[x*z**4/br(l[neg[0]],l[neg[1]])**8 for x in pair(L,[R]*4)]
        expected=-br(t[0],t[1])**2*h0/q**2
        assert val==[0,expected];vals.append(str(expected))
    return dict(seed=seed,ratio=str(q),mirror=swap,mass_residue=vals[0],checked_components=3)
def ward(l,t,ref,delta):
    u=[br(i,ref) for i in l];d=[br(i,delta)/q for i,q in zip(l,u)]
    kap=br(delta,ref);assert kap
    for i,j in combinations(range(6),2):
        assert d[i]-d[j]==kap*br(l[i],l[j])/(u[i]*u[j])
    for i in range(6):
        oth=[k for k in range(6) if k!=i]
        assert not sum(br(t[i],t[j])*u[j] for j in oth)
        for a,b in combinations(oth,2):
            assert not sum(br(t[i],t[j])*curv(t,oth,a,b,(j,i)) for j in oth)
def main():
    controls();tests=[]
    for seed in (137,142,281,681):
        l,t=T.m.frame(6,seed)
        refs=[tuple(map(Q,(1,k))) for k in (3,7,11,17,23,31) if all(br(q,(1,k)) for q in l)]
        v=amplitude(l,t,refs[0]);assert v and all(amplitude(l,t,q)==v for q in refs[1:])
        ward(l,t,refs[0],refs[1])
        p=(2,4,0,5,1,3);assert amplitude([l[i] for i in p],[t[i] for i in p],refs[0])==v
        h=list(map(Q,(2,-3,4,1,3,2)))
        ll=[tuple(a*q for a in z) for z,q in zip(l,h)];tt=[tuple(a/q for a in z) for z,q in zip(t,h)]
        assert amplitude(ll,tt,refs[0])*__import__('math').prod(q**4 for q in h)==v
        tests.append(dict(seed=seed,reference_count=len(refs),physical_MHV=str(v)))
    signs=[physical(seed,q,flip) for seed in (137,142) for q in (Q(3,2),Q(-4,3)) for flip in (False,True)]
    files=[W/f for f in ('A0011_mhv_global.py','A0011_mhv_connection.py','A0011_mhv_reference.py','A0011_quintic_covariant.py','A0011-quintic-covariant.json','A0010-graviton-lower.json')]
    return dict(tests=tests,cut_checks=signs,completion=['0','pair sum - 2 metric - spin'],mirror_same=True,
       gauge='No additional polynomial from the two homogeneous extreme sextic bases has been included.',sha256={p.name:digest(p) for p in files})
if __name__=='__main__':print(json.dumps(main(),indent=1))

