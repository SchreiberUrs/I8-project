"""Degree-24 spinor interpolation on OGr(2,5) from full signed label orbits."""
from ward_simplex_representations import *
from five_ray_ward_sites import sample,mod,P,ROOT
from itertools import permutations,product
from functools import cache
from collections import defaultdict
from flint import nmod_mat
import numpy as np,json,hashlib,sys
def setup():
    i=next(h for h in range(1,P) if h*h%P==P-1);one=np.eye(2,dtype=np.int64)
    X=np.array([[0,1],[1,0]],np.int64);Y=np.array([[0,-i],[i,0]],np.int64);Z=np.diag([1,-1])
    g=np.stack([np.kron(X,one),np.kron(Y,one),np.kron(Z,X),np.kron(Z,Y),np.kron(Z,Z)])%P
    for a in range(5):
        for b in range(5):assert np.array_equal((g[a]@g[b]+g[b]@g[a])%P,2*int(a==b)*np.eye(4,dtype=np.int64))
    return i,g
def ray_spinor(a,g,i,per):
    mat=[]
    for row in a:
        w=np.array([mod(x)*(1 if j<3 else i)%P for j,x in enumerate(row)],np.int64)[list(per)]
        mat.extend((w@g.reshape(5,16)%P).reshape(4,4).tolist())
    A=nmod_mat(mat,P);K,dim=A.nullspace();assert dim==1
    return np.array([int(K[j,0]) for j in range(4)],np.int64)
def basis(D):
    exp=[(a,b,c,D-a-b-c) for a in range(D+1) for b in range(D-a+1) for c in range(D-a-b+1)]
    ix={v:i for i,v in enumerate(exp)};cols=defaultdict(list)
    for j,v in enumerate(exp):
        orbit=[ix[tuple(v[t^h] for t in range(4))] for h in range(4)]
        if j!=min(orbit):continue
        z=(v[2]+v[3])%2*2+(v[1]+v[3])%2
        for x in range(4):
            sg=[(-1)**((x&h).bit_count()) for h in range(4)]
            if any(orbit[h]==j and sg[h]<0 for h in range(4)):continue
            cols[z,x].append((orbit,sg))
    assert sum(map(len,cols.values()))==len(exp)
    return np.array(exp,np.int64).T,cols
def run(save):
    i,g=setup();exp,cols=basis(24);spec={}
    for k,v in cols.items():spec[k]=np.array([a for a,b in v],np.int64),np.array([b for a,b in v],np.int64)
    blocks={k:[] for k in cols};receipts=[];full=False
    for seed in range(21599,21620):
        a,ops=sample(seed,5,(1,1,1,-1,-1));points=np.stack([ray_spinor(a,g,i,per) for per in permutations(range(5))]);mat=np.ones((120,exp.shape[1]),np.int64)
        for j in range(4):
            powtab=np.ones((25,120),np.int64)
            for k in range(24):powtab[k+1]=powtab[k]*points[:,j]%P
            mat=mat*powtab[exp[j]].T%P
        rr={}
        for key,(indices,sg) in spec.items():
            val=((mat[:,indices]*sg).sum(axis=2))%P
            blocks[key].append(val)
            rank=int(nmod_mat(np.vstack(blocks[key]).tolist(),P).rank());rr[str(key)]=[len(cols[key]),rank]
        receipts.append(dict(seed=seed,group_orbits=len(points),blocks=rr,total_rank=sum(v[1] for v in rr.values())))
        print(seed,receipts[-1]['total_rank'],'of',exp.shape[1],flush=True)
        if receipts[-1]['total_rank']==exp.shape[1]:full=True;break
    assert full
    files=(Path(__file__),ROOT/'five_ray_ward_sites.py',ROOT/'ward_simplex_representations.py')
    z=dict(input_sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in files},prime=P,sqrt_minus_one=i,spinor_degree=24,receipts=receipts)
    from math import factorial
    total=0;alternating=0;classes=[]
    for pos in range(6):
        from itertools import combinations
        for per in permutations(range(5)):
            cycles=[];rem=set(range(5))
            while rem:
                a=min(rem);cy=[]
                while a in rem:rem.remove(a);cy.append(a);a=per[a]
                cycles.append(cy)
            for neg in combinations(range(5),pos):
                h=[1]+[0]*13
                for cy in cycles:
                    size=len(cy);sg=(-1)**sum(i in neg for i in cy)
                    for k in range(size,14):h[k]+=sg*h[k-size]
                tr=(h[12]-h[10])*(h[12]-h[8])-(h[13]-h[9])*(h[11]-h[9])
                total+=tr;alternating+=(-1)**(5-len(cycles))*tr
    assert total==4*32*factorial(5) and alternating==2*32*factorial(5)
    z["trivial_multiplicity"]=4;z["permutation_sign_multiplicity"]=2
    if save:(ROOT/"five-ray-single-centers.json").write_text(json.dumps(z,indent=2)+'\n',encoding='ascii')
if __name__=='__main__':run('--save' in sys.argv)
