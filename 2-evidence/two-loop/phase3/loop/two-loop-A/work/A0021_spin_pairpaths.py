"""Sum both orders on each twice-occupied path with a Dirichlet integral on one cube."""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import product,permutations,combinations
from math import prod,factorial,lcm
from time import perf_counter
import json,sys
from A0021_spin_paths import normal,bcheck,vol_hessians,waves,sources,dot,eta,subs,np,fmpz_mpoly_ctx,controls
from A0004_tensor import rising,radial
@cache
def proj(shapes):
    P,L,r=normal(shapes);a=[1+len(x) for x in shapes];pol=[(tuple(map(int,e)),int(v)) for e,v in P.terms()]
    out={}
    for ex in product(*(range(10) if k==3 else (0,) for k in a)):
        j=9-sum(ex)
        if j<0:continue
        v=Q()
        for powers,t in pol:
            shifts=[u+h+j for u,h in zip(ex,powers)]
            v+=t*prod(rising(m,x) for m,x in zip(a,shifts))*radial(11+2*r+2*j,*(m+x for m,x in zip(a,shifts)))
        out[ex]=-v/(L*2**r*factorial(j)*prod(map(factorial,ex)))
    return out
@cache
def weights(j,r,side):
    # side=0 integrates over both orders, +1 over t>=s, -1 over s>=t.
    ar=[]
    for a,b in product(range(j+1),repeat=2):
        v=Q(factorial(a+b+r+1)*factorial(r),factorial(a+b+2*r+2))
        v*=Q(int(side<=0),a+r+1)+Q(int(side>=0),b+r+1)
        ar.append(v)
    L=lcm(*(v.denominator for v in ar))
    return L,tuple(int(v*L) for v in ar)
def sampler(P,vs):
    k=len(vs);ring=fmpz_mpoly_ctx.get(tuple('t'+str(i) for i in range(k)));xs=ring.gens()
    poly=ring.constant(dot(P,P))+sum(2*dot(P,p)*x for p,x in zip(vs,xs))
    for i,j in combinations(range(k),2):poly+=2*dot(vs[i],vs[j])*xs[i]*xs[j]
    @cache
    def terms(j):return [(tuple(map(int,e)),int(c)) for e,c in (poly**j).terms()]
    @cache
    def mass(j,pairs):
        # A chamber restriction can be applied with r=0 for a literal ordered check.
        prs=[(a,b,r,side) for a,b,r,side in pairs if r or side];covered={q for a,b,r,s in prs for q in (a,b)}
        sing=tuple(i for i in range(k) if i not in covered);L=lcm(*range(1,j+2))
        packet=[(a,b,weights(j,r,side)) for a,b,r,side in prs]
        key=(j,tuple(sorted(covered^set(range(k)))))
        total=0;S0,cols=single_terms(key,sing)
        D=S0*prod(x[0] for a,b,x in packet);g=j+1
        for e,c in cols:
            for a,b,(den,z) in packet:c*=z[g*e[a]+e[b]]
            total+=c
        return Q(total,D)
    @cache
    def single_terms(key,sing):
        j=key[0];L=lcm(*range(1,j+2));d=L**len(sing)
        return d,[(e,c*(d//prod(e[i]+1 for i in sing))) for e,c in terms(j)]
    def eval0(groups,direct=False):
        sh=tuple(''.join('uuvvz'[i] for i in g) for g in groups)
        paths=[len(g) for g in groups];mul=prod(map(factorial,paths));value=Q()
        for ex,cf in proj(sh).items():
            j=9-sum(ex);pairs=tuple((v[0],v[1],r) for v,r in zip(groups,ex) if len(v)==2)
            mul0=mul*prod((2*dot(vs[a],vs[b]))**r for a,b,r in pairs)
            if not mul0:continue
            if direct:
                z=sum((mass(j,tuple((a,b,r,side) for (a,b,r),side in zip(pairs,sides))) for sides in product((-1,1),repeat=len(pairs))),Q())
            else:z=mass(j,tuple((a,b,r,0) for a,b,r in pairs))
            value+=cf*mul0*z
        return value
    return eval0
def main(rank):
    st=perf_counter();controls();fi,ps,hs,sp=waves(rank=rank);basis=np.eye(11,dtype=np.int64);spin=sources(sp,basis[4]);H,Pi,J,frac=vol_hessians(hs,kernels=True)
    M=(J@eta).reshape(66,121)@(J@eta).transpose(0,2,1).reshape(66,121).T;edge=[Pi,Pi@M@Pi,Pi@M@Pi@M@Pi]
    QH=[[z@a for z in H] for a in edge]
    @cache
    def end(s,t,i,j):return Q(sum(int(a)*int(b) for a,b in zip(QH[i][s].ravel(),QH[j][t].T.ravel())),(4*frac)**2*18**(2+i+j))
    buckets=Counter();counts=Counter();nonzero=Counter();tests=[];controls0={};assignments=[]
    for count in (4,5):
        labels=tuple(range(count));left=31^sum(1<<j for j in labels);cache0={}
        for ferm,num in spin.items():
            a,b,c,d=ferm;sign=(-1)**sum(x>y for j,x in enumerate(ferm) for y in ferm[j+1:])
            for S in subs(left):
                P=ps[a+5]+ps[b+5]+sum((ps[j] for j in range(5) if S>>j&1),start=ps[0]*0)
                get=sampler(P,[ps[i] for i in labels])
                for alloc in product(range(3),repeat=count):
                    group=tuple(tuple(i for i,g in enumerate(alloc) if g==j) for j in range(3))
                    occ=tuple(map(len,group))
                    if max(occ)>2:continue
                    z=get(group);v=sign*num*end(S,left^S,occ[0],occ[1])*z
                    tag=str((count,occ[2],sum(i>0 for i in occ)))
                    buckets[tag]+=v;counts[tag]+=prod(map(factorial,occ));nonzero[tag]+=bool(v)
                    assignments.append([ferm,S,group,str(v)])
                    if a==0 and b==1 and S==0 and alloc in ((0,0,1,2),(0,0,1,1,2)):
                        literal=get(group,True);assert literal==z;tests.append([count,str(z)])
                        shape=tuple(''.join('uuvvz'[i] for i in g) for g in group);controls0[str(shape)]=bcheck(shape)
                controls()
    from hashlib import sha256
    factored={}
    if 'factors' in sys.argv:
        scal=Counter()
        for ferm,S,groups,value in assignments:
            occ=tuple(map(len,groups));tag=str((sum(occ),occ[2],sum(i>0 for i in occ)))
            assert spin[tuple(ferm)]
            scal[tag,tuple(ferm)]+=Q(value)/spin[tuple(ferm)]
        factored['polarization_independent_coefficients']={tag:{','.join(map(str,ferm)):str(scal[tag,ferm]) for ferm in spin} for tag in buckets}
    assert any(buckets.values()) and len(tests)==2
    assert all(not v for k,v in buckets.items() if k.startswith('(4,'))
    assert all(v for k,v in buckets.items() if k.startswith('(5,'))
    print(json.dumps(dict(**factored,tangent_rank=rank,ordered_placements=counts,nonzero_order_summed_groups=nonzero,
        residues_by_number_of_metric_insertions_C_line_insertions_occupied_paths={k:str(v) for k,v in sorted(buckets.items())},
        independent_ordered_chamber_sums=tests,independent_Cartesian_normal_checks=controls0,
        total_number_of_ordered_placements=sum(counts.values()),number_of_summed_groups=len(assignments),
        exact_payload_sha256=sha256(json.dumps(assignments,separators=(',',':')).encode()).hexdigest(),
        seconds=perf_counter()-st,scope='Physical determinant Pauli ends, principal derivative metric/Maxwell insertions, at most two of the four or five marked kinetic insertions per path. Each bucket strips its common couplings and symmetry factor.'),indent=2))
if __name__=='__main__':main(int(sys.argv[1]))

