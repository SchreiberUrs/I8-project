"""Independent rational replay of the two sparse lower combinations.
Compare the compact sector tensors against an archived, fully polarized
exact state in all five residual exterior degrees, including star."""
from A0010_thin import *
from A0010_sew import M
from A0006_benchmark import controls
from itertools import product

def archive(G,col):
    get=V.V.inputs;V.V.inputs=lambda:(col,None)
    try:reps,secs=V.compile_sectors(G)
    finally:V.V.inputs=get
    raw={}
    for b,sec in enumerate(secs):raw.update(V.sector(b,reps,sec))
    out=defaultdict(Rat)
    for k,v in raw.items():
        m,s=V.A.A.F.star(k);out[k]+=v/2;out[m]+=s*v/2
    return out

def prove():
    controls();F.setring((0,));l,t=M.m.frame(6,137);G=M.hard(l,t);L,R=G[:4],G[4:]
    chi=Path(__file__).resolve().parents[3]/'work/two-loop/chi9-seven'
    ker=[[Rat(a) for a in r] for r in json.loads((chi/'SEXTIC-HOMOGENEOUS-KERNEL.json').read_bytes())['kernel']]
    c=[[sum(a*b for a,b in zip(q,vs)) for vs in zip(*ker)] for q in mix]
    tensors=make(covariants(L,R));base=archive(G,[0]*len(c[0]))
    z=[]
    for j,col in enumerate(c):
        changed=archive(G,col);allres=[]
        for b in range(5):
            masks=[sum(1<<i for i in p) for p in combinations(range(4),b)]
            inp=np.array([[(7*f+3)*(h+2)**2+(-1)**h*(f+2)**2 for h in range(len(masks))] for f in range(4)],dtype=np.int64)
            total=0
            for ids in product(range(len(masks)),repeat=4):
                k=sum(masks[h]<<(4*f) for f,h in enumerate(ids))
                total+=(changed[k]-base[k])*prod(int(inp[f,h]) for f,h in enumerate(ids))
            v=inp if b!=3 else (inp[:,::-1]*np.array([1,-1,1,-1]))@V.J.K.JR
            n=v.shape[1];pa,pb=np.array(list(combinations_with_replacement(range(n),2))).T
            x,y=[(v[g,pa]*v[g+1,pb]+v[g,pb]*v[g+1,pa])%P*pow(2,-1,P)%P for g in (0,2)]
            T=tensors[min(b,4-b)][0,j].reshape(len(pa),len(pa))
            val=int((x@T%P)@y%P);assert val==F.red(total),(j,b,val,F.red(total))
            allres.append(val)
        z.append(allres)
    return dict(seed=137,prime=P,columns=mix,all_sectors=z)
if __name__=='__main__':print(json.dumps(prove(),indent=2))

