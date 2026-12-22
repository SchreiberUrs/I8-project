"""Detect the compatible positive-angular eight-plane action on rank-at-most-seven momenta."""
from collections import Counter,defaultdict
from itertools import combinations
from math import comb,prod
from time import perf_counter
import json
import physical_gravitino_cut
from flint import fmpz_mat
from A0020_gale_price_rank import load
from A0020_gale_terms import safe
from A0013_angular_transfer import controls

def tableau_tests(shapes):
    # The covariant of a highest weight tableau is the product of its northwest
    # column minors. On a diagonal rank-r matrix this is nonzero precisely when
    # no column has more than r boxes. Independently test the complete exterior
    # flattenings on rectangular, non-diagonal integer matrices of each rank.
    tests=0
    for n,nu in shapes:
        h=n-5
        for r in range(min(4,h)+1):
            x=fmpz_mat([[sum((i+2)**k*(j+3)**k for k in range(r)) for j in range(h)] for i in range(4)])
            assert x.rank()==r
            def minor(ii,jj):
                return int(fmpz_mat([[x[i,j] for j in jj] for i in ii]).det())
            cols=[sum(k>i for k in nu) for i in range(max(nu,default=0))]
            val=prod(minor(range(k),range(k)) for k in cols)
            assert bool(val)==(len(nu)<=r);tests+=1
            for k in set(cols):
                nonzero=any(minor(ii,jj) for ii in combinations(range(4),k) for jj in combinations(range(h),k))
                assert nonzero==(k<=r);tests+=1
    return tests

def calculate():
    st=perf_counter();angular=load('A0020-angular-gale-rank');a20=load('A0020-closed-caps')
    abs5=load('A0021-rankfive');counts=defaultdict(Counter);Ls=defaultdict(Counter);shapes=set()
    for n,j,m,mu,nu,old,L,alt,cc,tr,I in angular['rows']:
        nu=tuple(nu)
        if n==9 and not safe(n,nu):L=alt
        if not L*I:continue
        assert len(nu)<=min(4,n-5) and sum(nu)==j
        counts[n][len(nu)]+=L*I;Ls[n,len(nu)][j]=max(L,Ls[n,len(nu)][j]);shapes.add((n,nu))
    assert all(sum(counts[n].values())==a20['compatible_angular_eight']['by_grade'][str(n)] for n in range(4,10))
    above=[sum(sum(v for l,v in q.items() if l>r) for q in counts.values()) for r in range(4)]
    assert above==[2058598,279279,4483,0]
    total=abs5['total'];caps=[min(above[0],abs5['upper_on_rank_above_four']),min(above[1],abs5['upper_on_rank_above_five']),*above[2:]]
    budget=[total-caps[0]]+[a-b for a,b in zip(caps,caps[1:])];assert sum(budget)==total
    sites={};details=[]
    for n in range(5,10):
        v=abs5['by_arity'][str(n)];orig=v['largest_section_space_by_jet']
        base=max(orig['0'],Ls[n,0].get(0,0))
        l1={j:max(int(orig.get(str(j),0)),L) for j,L in Ls[n,1].items()}
        for j,L in orig.items():
            if int(j):l1[int(j)]=max(l1.get(int(j),0),L)
        rays=max(l1.values(),default=0);base=max(base,rays)
        sizes=[base,max(l1,default=0)*rays]
        for r in (2,3):
            num=0
            for j,L in sorted(Ls[n,r].items()):
                dim=r*(n-5);grid=comb(dim+j-1,j);sites_j=j*grid*L
                assert L<=base
                num+=sites_j;details.append([n,r,j,L,dim,grid,sites_j])
            sizes.append(num)
        sites[n]=sizes
    return dict(source_angular_total=sum(map(lambda x:sum(x.values()),counts.values())),by_arity_and_normal_length=counts,
        maximal_section_dimensions=[[n,r,dict(v)] for (n,r),v in sorted(Ls.items())],
        projected_cap_above_4_5_6_7=above,combined_cap_above_4_5_6_7=caps,
        rank_4_to_7_budgets=budget,total=total,sites_rank_4_to_7_by_arity=sites,
        positive_grid_rows=details,non_diagonal_tableau_and_exterior_tests=tableau_tests(sorted(shapes)),
        proof_hypotheses='P r8 of a compatible nine-plane primitive is a closed angular action. Restrict the first arity and first nonzero normal jet to curves in planes through the four-plane. Orbit restriction to normal rank at most r retains precisely Cauchy diagrams of length at most r. Common ordinary evaluations follow by simultaneous confluent minors on a rational smooth chart.',seconds=perf_counter()-st)
if __name__=='__main__':
    controls();print(json.dumps(calculate(),indent=2))

