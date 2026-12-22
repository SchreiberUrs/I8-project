"""Physical-denominator lift of each single-pair constraint in the quartic residual sector.
Compare the extra residues introduced by its Bose sum to the two sewn targets."""
from A0011_quintic_cut import T,S,N,O,J,Q,angular_vector,pair,W,controls,Random
from itertools import combinations,permutations
from functools import cache
from hashlib import sha256
from pathlib import Path
from math import prod
import numpy as np,json
ED=list(combinations(range(6),2))
def ek(i,j):return (i,j) if i<j else (j,i)
def fixture(seed):
    l,r=T.m.frame(5,seed);p=T.four(l,r)
    s,b=(p[:,:2]@np.array([[1,1],[1,2]],dtype=object)).T
    c=angular_vector(s,(2,-3,5,-1));return np.column_stack((s,c,s,b-c,p[:,2:]))
def residue(P,u,cut):
    L=np.vstack((P,u));B=[x@J@x.T for x in np.hsplit(L,6)]
    om=np.zeros((5,5),dtype=object);om[:4,:4]=O
    Wd={};m={}
    for e in ED:
        a,b=e;mat=L[:,[2*a,2*a+1,2*b,2*b+1]]
        w=np.array([(-1)**j*N.det(np.delete(mat,j,axis=0)) for j in range(5)],dtype=object)
        assert not np.any(w@mat)
        Wd[e]=w;m[e]=w[4]
    assert [e for e,v in m.items() if not v]==[cut]
    def d(i,j):return m[ek(i,j)] if i!=j else 0
    @cache
    def scalar(i,j):
        h=[a for a in range(6) if a not in (i,j)]
        def k(a,b):
            if a==b:return 0
            if a==-1:return d(i,b)+d(j,b)
            if b==-1:return d(a,i)+d(a,j)
            return d(a,b)
        ls=[-1]+h;G=N.det(np.array([[k(a,b) for a in h] for b in h],dtype=object))
        gs=G*sum(k(a,b)**2 for a,b in combinations(ls,2));M=0
        for a,b in combinations(ls,2):
            x,y,z=[h for h in ls if h not in (a,b)]
            M+=k(a,b)**3*k(x,y)*k(y,z)*k(z,x)
        return (-2*gs,-Q(2,3)*M)
    main=[0,0];extra=[0,0]
    for i,j in ED:
        rem=[t for t in range(6) if t not in (i,j)]
        base=B[i]@om@B[j]
        @cache
        def X(c,d):return Wd[ek(j,c)]@base@Wd[ek(i,d)]
        total=0
        for c,d0,e,f in permutations(rem):
            poles=((i,j),ek(j,c),ek(i,d0),ek(j,e),ek(i,f))
            assert len(set(poles))==5
            if cut not in poles:continue
            numer=X(c,d0)*X(e,f);den=prod(m[a] for a in poles if a!=cut)
            total+=numer*Q(1,24)/den
        out=main if (i,j)==cut else extra
        for a,b in enumerate(scalar(i,j)):out[a]+=b*total
    return main,extra
def main():
    controls();rec=[];cross=[]
    for seed in (132,137):
        P=fixture(seed);basis=S.P.kernel(P@T.little(6));rng=Random(seed)
        for trial in range(3):
            u=np.array([rng.randint(-5,5) for _ in basis],dtype=object)@basis
            a,r=residue(P,u,(0,1));sewn=pair(P,[[u]]*4)
            assert a==sewn,(a,sewn)
            uu=u+Q(3,5)*P[0]-Q(7,11)*P[2]
            assert residue(P,uu,(0,1))==(a,r)
            rec.append(dict(seed=seed,trial=trial,direct=list(map(str,a)),reference_pole_contributions=list(map(str,r))))
            cross.append([*a,*r])
    from flint import fmpq_mat
    rank=fmpq_mat([[str(v) for v in row] for row in cross]).rank()
    return dict(single_pair_main_always_equals_sewing=True,division='five distinct physical pair masses per term; 24 reference permutations averaged',
                rank_of_six_samples_on_two_targets_and_two_cross_terms=rank,checks=rec,
                sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),W/'A0011_quintic_cut.py',W/'A0011_soft_pair_limit.py')})
if __name__=='__main__':print(json.dumps(main(),indent=1))

