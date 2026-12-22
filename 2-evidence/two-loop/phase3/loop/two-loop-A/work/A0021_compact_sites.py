"""Independent semistandard-tableau check of B19's common angular-site construction on A20 rows."""
from collections import Counter,defaultdict
from functools import cache
from pathlib import Path
from time import perf_counter
import json
from A0020_gale_price_rank import load
from A0020_gale_terms import safe
from A0013_angular_transfer import controls
@cache
def components(shape):
    cells=[(i,j) for i,n in enumerate(shape) for j in range(n)]
    T={};w=Counter();weights=((-1,-1),(-1,1),(1,-1),(1,1))
    def fill(k,a,b):
        if k==len(cells):w[a,b]+=1;return
        i,j=cells[k];floor=max(T.get((i,j-1),0),T.get((i-1,j),-1)+1)
        for d in range(floor,4):
            T[i,j]=d;x,y=weights[d];fill(k+1,a+x,b+y)
    fill(0,0,0)
    m={(a,b):w[a,b]-w[a+2,b]-w[a,b+2]+w[a+2,b+2] for a,b in w if a>=0 and b>=0}
    assert all(k>=0 for k in m.values()) and sum(k*(a+1)*(b+1) for (a,b),k in m.items())==sum(w.values())
    return {t:k for t,k in m.items() if k}
def main():
    st=perf_counter();data=load('A0020-angular-gale-rank')['rows'];B=Path(__file__).resolve().parents[2]/'two-loop-B'/'work'/'B19-sites.json'
    b=json.loads(B.read_bytes());new=defaultdict(set);sections=defaultdict(Counter);used=set()
    for n,j,m,mu,nu,old,L,alt,c,t,I in data:
        nu=tuple(nu)
        if n==9 and not safe(n,nu):L=alt
        if not L*I:continue
        used.add(nu);new[n,len(nu)].add(j)
        for r in range(len(nu),4):
            for R,k in components(nu).items():sections[n,j,r][m,tuple(mu),R]+=L*k
    sites={};by={}
    for n in range(5,10):
        z=b['sites'][str(n)];tab=[[max(sections[n,j,r].values(),default=0) for j in range(5)] for r in range(4)]
        assert all(t==z['all_types_per_component_by_normal_rank'][str(r)] for r,t in enumerate(tab))
        rows=[tab[0][0]];nest=[]
        for r in range(1,4):
            levels=[v if j in new[n,r] and j else 0 for j,v in enumerate(tab[r])]
            sizes=[max(levels[j:]) for j in range(1,5)]
            assert sizes==z['nonzero_jet_schedule'][str(r)]['nested_node_counts'];rows.append(sum(sizes));nest.append(sizes)
        sites[n]=rows;by[n]=nest
    print(json.dumps(dict(sites_rank_4_to_7_by_arity=sites,total_momentum_tuples_by_rank=list(map(sum,zip(*sites.values()))),
        nested_positive_nodes=by,tableaux_branching=[[list(shape),[[*t,k] for t,k in sorted(components(shape).items())]] for shape in sorted(used)],
        independent_agreement='All 100 Spin(4) section maxima and the 60 positive-rank nested node counts agree with B19. The primary input for the independent branching pass is A20 angular-Gale data.',
        seconds=perf_counter()-st),indent=2))
if __name__=='__main__':controls();main()

