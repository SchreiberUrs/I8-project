"""Polynomial boundary data on each physical divisor for both outer Fock sectors.
Four arbitrary flavour tests are kept independent. No Gram or chart denominator occurs."""
from A0011_quartic_pole import fixture,ek,ED,T,S,N,O,J,Q,pair,W,controls,Random
from pathlib import Path
from itertools import permutations,combinations
from math import prod
from hashlib import sha256
import json,numpy as np
def dual(ds,J6):
    a,b,c=ds
    return (a@J6@b)*c-(a@J6@c)*b+(b@J6@c)*a
def lift(P,u,cut):
    i,j=cut;ls=[a for a in range(6) if a not in cut]
    mass={e:N.det(P[:,[2*e[0],2*e[0]+1,2*e[1],2*e[1]+1]]) for e in ED}
    assert [e for e,m in mass.items() if not m]==[cut]
    om=np.zeros((5,5),dtype=object);om[:4,:4]=O
    bb=[];nu=[]
    for row in u:
        z=np.vstack((P,row));bb.append([b@J@b.T for b in np.hsplit(z,6)])
        refs={}
        for a in ls:
            for b in cut:
                t=z[:,[2*a,2*a+1,2*b,2*b+1]]
                n=np.array([(-1)**k*N.det(np.delete(t,k,axis=0)) for k in range(5)],dtype=object)
                assert n[4]==mass[ek(a,b)] and not np.any(n@t)
                refs[ek(a,b)]=n
        nu.append(refs)
    def X(x,y,c,d):
        return nu[x][ek(j,c)]@bb[x][i]@om@bb[y][j]@nu[y][ek(i,d)]
    nn=[]
    for c,d,e,f in permutations(ls):
        excluded={cut,ek(j,c),ek(i,d),ek(j,e),ek(i,f)};assert len(excluded)==5
        nn.append(X(0,1,c,d)*X(2,3,e,f)*prod(v for edge,v in mass.items() if edge not in excluded))
    assert len(set(nn))==1
    def B(a,b):
        if a==b:return 0
        if a==-1:return mass[ek(i,b)]+mass[ek(j,b)]
        if b==-1:return B(b,a)
        return mass[ek(a,b)]
    child=[-1]+ls
    gs=N.det(np.array([[B(a,b) for a in ls] for b in ls],dtype=object))*sum(B(a,b)**2 for a,b in combinations(child,2))
    M=0
    for a,b in combinations(child,2):
        x,y,z=[k for k in child if k not in (a,b)]
        M+=B(a,b)**3*B(x,y)*B(y,z)*B(z,x)
    return [nn[0]*v for v in (-2*gs,-Q(2,3)*M)],prod(v for edge,v in mass.items() if edge!=cut)
def main():
    controls();J6=T.little(6);rec=[]
    for seed in (132,137):
        P=fixture(seed);ker=S.P.kernel(P@J6);gen=Random(seed*477)
        for d in (1,3):
            rows=[[np.array([gen.randint(-3,3) for _ in ker],dtype=object)@ker for k in range(d)] for h in range(4)]
            us=[r[0] if d==1 else dual(r,J6) for r in rows]
            v=pair(P,rows);assert v==pair(P,[[u] for u in us])
            a,den=lift(P,us,(0,1));assert [k/den for k in a]==v
            for h in range(4):
                for k in range(d):rows[h][k]=rows[h][k]+Q(1,3)*P[(h+k)%4]
            pp=[r[0] if d==1 else dual(r,J6) for r in rows]
            assert lift(P,pp,(0,1))==(a,den)
            order=(3,1,4,2,5,0);Pg=np.column_stack([P[:,2*k:2*k+2] for k in order])
            ug=[np.concatenate([u[2*k:2*k+2] for k in order]) for u in us]
            assert lift(Pg,ug,ek(order.index(0),order.index(1)))==(a,den)
            rec.append(dict(seed=seed,degree=d,cut_read=list(map(str,v)),physical_other_mass_product=str(den)))
    return dict(records=rec,reference_permutations_per_read=24,quartic_restriction='+1 symplectic identification from wedge^3 to wedge^1',
        sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),W/'A0011_quartic_pole.py',W/'A0011_quintic_cut.py')})
if __name__=='__main__':print(json.dumps(main(),indent=1))

