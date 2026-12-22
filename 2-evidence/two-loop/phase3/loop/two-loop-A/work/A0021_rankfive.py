"""Upper bound on lower products requiring rank above five, after collinear normal recoil."""
from itertools import combinations
from time import perf_counter
import json
import physical_gravitino_cut
import numpy as np
from A0012_physical_spin11 import primitive,primes
from A0020_spin_factors import char,dims,conjugate
from A0013_pole_dimensions import weights
from A0020_gale_price_rank import load
from A0020_gale_terms import safe
from A0013_angular_transfer import controls
def calc(shapes,N,p):
    g=np.array(list(combinations(range((N+1)//2),3)),dtype=np.int64).T;x,y,z=g;b=len(x)
    rt=np.array([pow(primitive(N,p),k,p) for k in range(N)],dtype=np.int64)
    f=np.array([a*x+c*y+d*z for a in (-1,1) for c in (-1,1) for d in (-1,1)])
    ec=weights(rt[f%N],8,p);sch=char(np.vstack((ec,np.full((1,b),p,dtype=np.int64))))
    w=np.where(x==0,1,2)
    for i,j in combinations(range(3),2):
        for q in (2*(g[i]-g[j]),2*(g[i]+g[j])):w=w*(1-rt[q%N])%p*(1-rt[-q%N])%p
    return np.array([int((w*sch(m)%p).sum())*pow(N**3,-1,p)%p for m in shapes])
def main():
    controls();st=perf_counter();base=load('A0020-gale-rank')['rows'];r4=load('A0021-lowrank');c=load('A0020-closed-caps')['closed_nine']
    known={():1,**{(k,):v for k,v in enumerate((1,0,1,0,3,0,1,0,1)) if k},(1,1):1,(1,1,1,1):1}
    shapes=sorted(set(tuple(z[3]) for z in base if z[1] and len(z[4])==1)|set(known))
    lim=max(dims(conjugate(m),8) for m in shapes);degree=max(sum(min(q,8-q) for q in m) for m in shapes)+8
    N=31;assert degree<N
    ds=1;v=np.zeros(len(shapes),object);ps=[]
    for p in primes(N):
        v+=ds*((calc(shapes,N,p).astype(object)-v)*pow(ds,-1,p)%p);ds*=p;ps.append(p)
        if ds>2*lim:break
    assert all(0<=u<=lim for u in v)
    p=next(primes(37));assert np.array_equal(v%p,calc(shapes,37,p))
    spin=dict(zip(shapes,map(int,v)));assert all(spin[m]==k for m,k in known.items())
    par=load('A0020-parity');it={(tuple(mu),tuple(nu)):v for mu,nu,c0,d0,v,s in par['trace_bounds']}
    result={};details=[]
    for n in range(4,10):
        lo=r4['by_arity'][str(n)];hx=lo['rank_four_singlet_cap'];orig=0;jmax=0
        largest={0:lo['rank_four_momentum_sites_for_first_symbols']}
        count1=count2=0
        for nn,j,m,mu,nu,old,L,alt,cc,tt,I in base:
            if nn!=n or not j:continue
            mu=tuple(mu);nu=tuple(nu)
            if nn==9 and not safe(nn,nu):L=alt
            count=L*I
            if 2*m==12-j and mu==tuple(8-k for k in reversed(mu)):count=L*((I+it[mu,nu])//2)
            cap=count
            if len(nu)==1:
                cap=min(count,L*spin[mu]);count1+=cap
                if count:
                    jmax=max(jmax,j);largest[j]=max(largest.get(j,0),L)
            else:count2+=cap
            orig+=count;hx+=cap;details.append([nn,j,m,list(mu),list(nu),L,count,cap])
        assert orig==sum(c['by_jet'][str(n)][1:])
        result[n]=dict(rank_above_five=min(hx,lo['rank_above_four_cap']),undetected_zero_jet=lo['rank_four_singlet_cap'],
            single_row_normal_Schur=count1,longer_normal_Schur=count2,largest_section_space_by_jet=largest,
            maximal_recoil_jet=jmax,common_four_plane_sites=max(largest.values()),
            five_plane_sites=jmax*max((z for j,z in largest.items() if j),default=0) if n>5 else 0)
    need=1+sum(z['rank_above_five'] for z in result.values())
    print(json.dumps(dict(grid=N,degree_bound=degree,dimension_bound=lim,primes=ps,second_grid=[37,p],Spin6_singlets=[[list(m),v] for m,v in spin.items()],
        exterior_controls={str(k):v for k,v in known.items()},rows=details,by_arity=result,upper_on_rank_above_five=need,
        upper_on_rank_above_four=r4['upper_on_rows_with_rank_above_four'],total=r4['total'],seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()

