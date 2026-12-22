"""Sharp budgets for whole size-preserving signed label orbits on the five-ray scalar section space."""
from five_ray_single_centers import *
from itertools import combinations
from math import factorial
from time import monotonic
from functools import cache
import random

@cache
def tables(seed):
    i,g=setup();exp,cols=basis(24);spec={k:(np.array([a for a,b in v],np.int64),np.array([b for a,b in v],np.int64)) for k,v in cols.items()}
    a,ops=sample(seed,5,(1,1,1,-1,-1));perms=list(permutations(range(5)))
    pts=np.stack([ray_spinor(a,g,i,per) for per in perms]);mat=np.ones((120,exp.shape[1]),np.int64)
    for j in range(4):
        tt=np.ones((25,120),np.int64)
        for k in range(24):tt[k+1]=tt[k]*pts[:,j]%P
        mat=mat*tt[exp[j]].T%P
    return {k:(mat[:,ii]*sg).sum(axis=2)%P for k,(ii,sg) in spec.items()}

@cache
def traces(per):
    cs=[];rem=set(range(5))
    while rem:
        a=min(rem);cy=[]
        while a in rem:rem.remove(a);cy.append(a);a=per[a]
        cs.append(cy)
    total=0
    for neg in range(32):
        h=[1]+[0]*13
        for cy in cs:
            size=len(cy);sg=(-1)**sum(neg>>i&1 for i in cy)
            for j in range(size,14):h[j]+=sg*h[j-size]
        total+=(h[12]-h[10])*(h[12]-h[8])-(h[13]-h[9])*(h[11]-h[9])
    assert total%32==0;return total//32

def opt(parts,seed0,saverec=False):
    perms=list(permutations(range(5)));D=tables(21599);keys=sorted(D,key=lambda k:-D[k].shape[1])
    dims={k:D[k].shape[1] for k in keys};hw={k:[] for k in keys}
    H=[p for p in perms if tuple(parts[j] for j in p)==parts]
    low=sum(traces(p) for p in H)//len(H);assert low*len(H)==sum(traces(p) for p in H)
    by=defaultdict(list)
    for i,perm in enumerate(perms):
        assignment=[0]*5
        for j,t in enumerate(perm):assignment[t]=parts[j]
        by[tuple(assignment)].append(i)
    assert all(len(v)==len(H) for v in by.values())
    families=list(by);m=len(families)
    # Distinct generic centers. Their first 4 were certified earlier; extra seeds ensure general representatives.
    arr=[(21599+i,f) for i in range(max(4,(low+m-1)//m+2)) for f in families]
    rng=random.Random(seed0);rng.shuffle(arr)
    # Buy distinct base points before recycling a base, so invariant subspaces of S5 are tested.
    prefix=[next(v for v in arr if v[0]==s) for s in sorted({a for a,b in arr})]
    arr=prefix+[v for v in arr if v not in prefix]
    # Each word gives |H| rows in each sign-character block. Only rank needed, precomputed from raw monomials.
    def probe(menu,details=False):
        out={}
        for k in keys:
            rows=np.vstack([tables(s)[k][by[f]] for s,f in menu])
            r=int(nmod_mat(rows.tolist(),P).rank());out[str(k)]=[dims[k],r]
            if not details and r!=dims[k]:return False
        return out if details else True
    if not probe(arr):raise ValueError(('missing directions',parts))
    l=low-1;u=len(arr)
    while u-l>1:
        h=(l+u)//2
        if probe(arr[:h]):u=h
        else:l=h
    menu=arr[:u]
    for v in list(reversed(menu)):
        if len(menu)==low:break
        t=[x for x in menu if x!=v]
        if probe(t):menu=t
    return dict(parts=parts,subgroup_order=len(H)*32,orbits_lower=low,selected=len(menu),menu=menu,proof=probe(menu,True),seed=seed0)

def run(save):
    sets=sorted({tuple(v) for n in range(5,10) for v in __import__('itertools').combinations_with_replacement(range(1,6),5) if sum(v)==n})
    best={};fn=ROOT/'five-ray-assignment-ranks.json'
    if fn.exists():best={tuple(s['parts']):s for s in json.loads(fn.read_bytes())['rows']}
    for v in sets:
        if v in best and best[v]['orbits_lower']==best[v]['selected']:continue
        st=monotonic()
        for offset in range(3):
            new=opt(v,3467+100*offset+sum(x*x for x in v))
            if v not in best or new['selected']<best[v]['selected']:best[v]=new
            if best[v]['selected']==best[v]['orbits_lower']:break
        print(v,best[v]['orbits_lower'],best[v]['selected'],'seconds',round(monotonic()-st,1),flush=True)
        if save:
            files=(Path(__file__),ROOT/'five_ray_single_centers.py',ROOT/'five_ray_ward_sites.py')
            z=dict(input_sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in files},prime=P,rows=[best[k] for k in sorted(best)])
            fn.write_text(json.dumps(z,indent=2)+'\n',encoding='ascii')
if __name__=='__main__':run('--save' in sys.argv)
