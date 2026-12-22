"""Physical Spin(4) branching, spectator SL(2) identities, and nine-field products killed by the stabilizer."""
from collections import Counter
from functools import cache
from itertools import combinations,combinations_with_replacement,product
from math import comb,gcd,prod
from time import perf_counter
import json
import physical_gravitino_cut
import numpy as np
from A0022_mixed_sew import fixture,E
from scipy.sparse import eye,kron,csr_matrix
from A0021_fixture import eta,dual,dot
from A0021_spin_bank import physical
from A0012_physical_kernels import free
from A0013_angular_transfer import controls
from flint import fmpq_mat

def add(*ws):return tuple(map(sum,zip(*ws)))
def transform(q):return q[0],(q[1]+q[2])//2,(q[1]-q[2])//2
def original(q):return q[0],q[1]+q[2],q[1]-q[2]
@cache
def branch(rank=4):
    # At ranks 3 and 4 the same Spin(4) subgroup acts on e2,e3,f2,f3.
    vs=[(0,0,0)]*3+[tuple(int(i==j)*s for j in range(3)) for i in range(3) for s in (-2,2)]
    spin=list(product((-1,1),repeat=3))*2
    h=Counter(add(x,y) for x,y in combinations_with_replacement(vs,2));h[0,0,0]-=1
    c=Counter(add(*p) for p in combinations(vs,3));s=Counter(add(x,y) for x in vs for y in spin);s.subtract(spin)
    out={}
    for kind,D,d in zip('HCS',(44,84,128),(h,c,s)):
        assert sum(d.values())==D
        ch=Counter({transform(q):n for q,n in d.items()});irreps={}
        for (t,a,b),v in ch.items():
            if a<0 or b<0:continue
            m=v-ch[t,a+2,b]-ch[t,a,b+2]+ch[t,a+2,b+2];assert m>=0
            if m:irreps[t,a,b]=m
        check=Counter()
        for (t,a,b),m in irreps.items():
            for i in range(-a,a+1,2):
                for j in range(-b,b+1,2):check[t,i,j]+=m
        assert ch==check and sum(m*(a+1)*(b+1) for (t,a,b),m in irreps.items())==D
        out[kind]=irreps
    return out

@cache
def fusion(j):
    # Highest-path magnetic columns give a triangular square of evaluations on the singlet multiplicity.
    rec=[(0,())]
    for a in j:
        rec=[(v,w+(v-b,)) for b,w in rec for v in range(abs(a-b),a+b+1,2)]
    return tuple(w for v,w in rec if not v)
@cache
def coeff(a,b,c,m,n):
    k=(a+b-c)//2;i=(a+m)//2;j=(b+n)//2
    if i<0 or i>a or j<0 or j>b or abs(m+n)>c:return 0
    def fell(x,t):return prod(range(x-t+1,x+1)) if t<=x else 0
    return sum((-1)**h*comb(k,h)*fell(i,k-h)*fell(a-i,h)*fell(j,h)*fell(b-j,k-h) for h in range(k+1))
def tensor(j,br,m):
    a=s=u=0;v=1
    for b,h,n in zip(j,br,m):
        c=a+h;v*=coeff(a,b,c,s,n);a=c;s+=n
    return v
def verify_fusion():
    checks=0;maxdet=0;profiles=0
    for n in range(1,6):
        for j in product((0,1,2),repeat=n):
            rows=fusion(j)
            if not rows:continue
            m=fmpq_mat([[tensor(j,br,v) for v in rows] for br in rows]);d=m.det()
            assert d
            assert all(m[i,i] for i in range(len(rows)))
            # Highest partial weights of a tested column cannot exceed the intermediate spin of its row.
            assert all(not m[i,l] for i in range(len(rows)) for l in range(i+1,len(rows)))
            dims=Counter({0:1})
            for a in j:
                C=Counter()
                for z,b in dims.items():
                    for h in range(-a,a+1,2):C[z+h]+=b
                dims=C
            assert len(rows)==dims[0]-dims[2]
            maxdet=max(maxdet,len(str(d)));checks+=len(rows)**2;profiles+=1
    return dict(nonempty_irrep_tuples=profiles,exact_clebsch_entries=checks,max_determinant_digits=maxdet)
def generators():
    _,gs,_,_=free();I=eye(32,dtype=np.int64,format='csr');J=eye(11,dtype=np.int64,format='csr')
    ds=[]
    for i,j in [(2,3),(3,2)]:
        v=np.zeros((11,11),dtype=np.int64);v[i,j]=1;v[dual[j],dual[i]]=-1
        sp=(gs[i]@gs[dual[j]]).tocsr();assert all(x%2==0 for x in sp.data);sp.data//=2
        for k in range(11):
            A=sp@gs[k]-gs[k]@sp-sum((int(v[l,k])*gs[l] for l in range(11)),start=csr_matrix((32,32),dtype=np.int64))
            assert not A.count_nonzero()
        ds.append((v,kron(csr_matrix(v),I,format='csr')+kron(J,sp,format='csr')))
    E0,F0=(s for v,s in ds);H=E0@F0-F0@E0
    assert not (H@E0-E0@H-2*E0).count_nonzero() and not (H@F0-F0@H+2*F0).count_nonzero()
    return ds,H,H@H+2*H+4*F0@E0

def weight(u):
    i,s=divmod(int(u),32);return tuple(2*(int(i==k)-int(i==dual[k]))+1-2*((s>>k)&1) for k in (4,2,3))
def witness(rank,ds,H,Cas):
    p,hs,base,_=fixture(rank);Up,Down=(s for v,s in ds)
    for v,g in ds:
        assert all(not np.any(v@t) for t in p) and all(not np.any(v@h+h@v.T) for h in hs)
        # Both hard three-form blades span invariant subspaces and the restriction has zero trace.
        for inds in ((2,3,4),(7,8,9)):
            assert not np.any(np.delete(v[:,inds],inds,axis=0)) and not np.trace(v[np.ix_(inds,inds)])
    ls=[];ranks=[];vectors=[]
    for i,(sg,m) in enumerate(zip((-1,-1,1,1),p[5:])):
        q=(-1,sg,sg);t=next(t for t in E if dot(t,m));T,ix,sc=physical(m,t)
        U=T[:,[a for a,k in enumerate(ix) if weight(k)==q]];assert not np.any(H@U)
        V=Cas@U;S=8*U-V
        assert not np.any(Cas@V-8*V) and not np.any(Up@S) and not np.any(Down@S)
        dims=[fmpq_mat(a.tolist()).rank() for a in (S,V)];assert sum(dims)==U.shape[1] and min(dims)>0
        one=[]
        for X in (S,V):
            j=next(j for j in range(X.shape[1]) if np.any(X[:,j]));w=X[:,j];w=w//gcd(*map(int,w))
            assert all(weight(z)==q for z in np.flatnonzero(w));one.append(w)
        assert np.array_equal(Down@(Up@one[1]),2*one[1]) and np.array_equal(Up@(Down@one[1]),2*one[1])
        ls.append(one);ranks.append(dims)
        vectors.append([[[int(z),int(w[z])] for z in np.flatnonzero(w)] for w in one])
    return dict(rank=rank,soft_weights=[[-1,s,s] for s in (-1,-1,1,1)],physical_dimensions_singlet_middle_triplet=ranks,
        individual_integer_waves=vectors,one_triplet_and_three_singlets='zero on every invariant multilinear form',
        two_triplets='A(Ev,Fw) = A(Fv,Ew) = -2 A(v,w) when other legs are singlets')
def main():
    controls();st=perf_counter();dom=branch();ds,H,C=generators()
    print(json.dumps(dict(branching={k:[[a,b,c,n] for (a,b,c),n in sorted(v.items())] for k,v in dom.items()},
        fusion_controls=verify_fusion(),nine_point_examples=[witness(r,ds,H,C) for r in (3,4)],seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()
