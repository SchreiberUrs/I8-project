"""Nonzero modular minors for injectivity of the all-boson projection, n=5,6,7.
No SU(4) invariance is imposed: this tests the whole even SUSY kernel.
Also computes Spin(10) singlets in exterior powers of the MW spinor over Z.
"""
from itertools import product,combinations,permutations
from collections import Counter
from math import comb,prod
from pathlib import Path
import json,random,time
P=1009;BOSONS=(0,3,5,6,9,10,12,15)
def bracket(a,b):return a[0]*b[1]-a[1]*b[0]
def det(a):
    if not a:return 1
    return sum((-1)**j*a[0][j]*det([r[:j]+r[j+1:] for r in a[1:]]) for j in range(len(a)))
def frame(n):
    rng=random.Random(800+n);ls=[(1,i+1) for i in range(n-2)]+[(1,0),(0,1)]
    ts=[(rng.randint(-9,9),rng.randint(-9,9)) for _ in range(n-2)]
    ts += [tuple(-sum(ls[i][a]*ts[i][b] for i in range(n-2)) for b in range(2)) for a in range(2)]
    assert bracket(ts[n-4],ts[n-3]) and bracket(ls[-2],ls[-1])
    assert all(sum(ls[i][a]*ts[i][b] for i in range(n))==0 for a,b in product(range(2),repeat=2))
    return ls,ts

def projection(n):
    ls,ts=frame(n);r=n-4;refa,refb=n-4,n-3;ms=[]
    for j in range(r):
        m=[0]*n;m[j]=bracket(ts[refa],ts[refb]);m[refa]=bracket(ts[refb],ts[j]);m[refb]=bracket(ts[j],ts[refa]);ms.append(m)
    table={}
    for q in range(r+1):
        for ids in combinations(range(n),2+q):
            table[ids]=[det([[ls[i][0] for i in ids],[ls[i][1] for i in ids]]+[[ms[j][i] for i in ids] for j in js])%P for js in combinations(range(r),q)]
    blocks={q:{'piv':{},'states':[],'minor':1} for q in product(range(r+1),repeat=4) if sum(q)%2==0}
    upper=sum(prod(comb(r,k) for k in q) for q in blocks);assert upper==2**(4*r-1)
    total=0;rng=random.Random(512+n);attempt=0
    while total<upper and attempt<500000:
        st=tuple(rng.choice(BOSONS) for _ in range(n));attempt+=1
        for state in (st,tuple(15-x for x in st)):
            occ=[tuple(i for i,x in enumerate(state) if x>>A&1) for A in range(4)];q=tuple(len(ids)-2 for ids in occ)
            if q not in blocks:continue
            block=blocks[q];piv=block['piv'];size=prod(comb(r,k) for k in q)
            if len(piv)==size:continue
            row=[1]
            for ids in occ:row=[x*y%P for x in row for y in table[ids]]
            for k,rr in sorted(piv.items()):
                x=row[k]
                if x:row=[(a-x*b)%P for a,b in zip(row,rr)]
            k=next((i for i,x in enumerate(row) if x),None)
            if k is None:continue
            block['minor']=block['minor']*row[k]%P
            inv=pow(row[k],-1,P);piv[k]=[x*inv%P for x in row];block['states'].append(state);total+=1
        if attempt%10000==0:print('Projection',n,'sampled',attempt,'rank',total,'/',upper,flush=True)
    assert total==upper,(n,total,upper)
    out={'n':n,'lambda':ls,'tilde_lambda':ts,'prime':P,'even_SUSY_kernel_dimension':upper,'all_boson_projection_rank':total,'sample_attempts':attempt,'blocks':[{'q':q,'dimension':len(b['piv']),'nonzero_echelon_pivot_product_mod_p':b['minor'],'selected_states':b['states']} for q,b in blocks.items()]}
    print('Projection',n,'rank',total,'full after samples',attempt,flush=True)
    return out

def spinor_singlets(k):
    weights=[v for v in product((-1,1),repeat=5) if sum(x<0 for x in v)%2==0]
    mult=Counter(tuple(sum(v[j] for v in vs)//2 for j in range(5)) for vs in combinations(weights,k))
    rho=(4,3,2,1,0);ans=0
    for perm in permutations(range(5)):
        sg=(-1)**sum(perm[i]>perm[j] for i in range(5) for j in range(i+1,5))
        for neg in product((-1,1),repeat=5):
            if sum(x<0 for x in neg)%2:continue
            key=tuple(rho[j]-neg[j]*rho[perm[j]] for j in range(5));ans+=sg*mult[key]
    assert ans>=0
    return ans

def fivepoint_bose():
    # Local MHV f at momentum degree 11 has one angle and six square brackets.
    # Fix the angle edge (0,1). Square degrees are then (3,3,2,2,2).
    edges=list(combinations(range(5),2));idx={e:i for i,e in enumerate(edges)}
    def generate(i,degrees):
        if i==len(edges):
            if not any(degrees):yield ()
            return
        a,b=edges[i]
        for k in range(min(degrees[a],degrees[b])+1):
            dd=list(degrees);dd[a]-=k;dd[b]-=k
            for rest in generate(i+1,dd):yield (k,)+rest
    stabilizer=[head+tail for head in [(0,1),(1,0)] for tail in permutations((2,3,4))]
    seen=set();witnesses=[];raw=0
    for mon in generate(0,[3,3,2,2,2]):
        raw+=1;orbit={}
        for perm in stabilizer:
            sg=1 if perm[0]<perm[1] else -1;v=[0]*len(edges)
            for (a,b),k in zip(edges,mon):
                aa,bb=perm[a],perm[b]
                if aa>bb:sg*=(-1)**k;aa,bb=bb,aa
                v[idx[(aa,bb)]]=k
            orbit.setdefault(tuple(v),{})[sg]=perm
        key=min(orbit)
        if key in seen:continue
        seen.add(key)
        assert set(orbit[key])=={-1,1}, 'A graph survived; this is not an obstruction claim'
        witnesses.append({'monomial':mon,'canonical':key,'positive_permutation':orbit[key][1],'negative_permutation':orbit[key][-1]})
    return {'raw_monomials':raw,'stabilizer_orbits':len(seen),'surviving_Bose_symmetrizations':0,'witnesses':witnesses}

def main():
    start=time.time();out={'projections':[projection(n) for n in (5,6,7)],'Spin10_exterior_MW_singlets':{str(k):spinor_singlets(k) for k in (0,4,8,16)},'fivepoint_weight16_Bose_test':fivepoint_bose(),'scope':'Nonzero minors prove characteristic-zero injectivity at the displayed 4D frame; a Clifford-rank/open-locus argument is required for the generic 10D conclusion.'}
    assert out['Spin10_exterior_MW_singlets']=={'0':1,'4':0,'8':0,'16':1}
    (Path(__file__).resolve().parents[1]/'results'/'bosonic-projection.json').write_text(json.dumps(out,indent=2)+'\n')
    print('Bosonic projection certificate passed, seconds',round(time.time()-start,2),flush=True)
if __name__=='__main__':main()
