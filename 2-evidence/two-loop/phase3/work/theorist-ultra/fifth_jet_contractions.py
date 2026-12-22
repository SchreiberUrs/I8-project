"""Crossed fifth normal symbol candidates from two horizontal minors and the remaining flag monomials."""
from flag_ogr_sampling import *
from functools import cache
from collections import Counter
from time import monotonic
@cache
def patterns(orders):
    m=sum(orders);out=[];seen=set()
    blocks=[];start=0
    for h in orders:blocks.append(tuple(range(start,start+h)));start+=h
    def norm(v):
        spec={};return tuple(spec.setdefault(x,len(spec)) for x in v)
    def record(p):
        if min(Counter(p).values())<2 or any(len({p[i] for i in r})<len(r) for r in blocks):return
        if p in seen:return
        group=[]
        for comb in product(*[tuple(permutations(r)) for r in blocks]):
            v=sum(comb,());s=(-1)**sum(x>y for i,y in enumerate(v) for x in v[:i]);group.append((norm(tuple(p[i] for i in v)),s))
        seen.update(v for v,s in group)
        if (p,-1) not in group:out.append(tuple(tuple(p[i] for i in b) for b in blocks))
    def rec(v):
        if len(v)==m:record(v);return
        for i in range(max(v,default=-1)+2):rec(v+(i,))
    rec(());return out
def star(rows):
    dim,n=rows.shape;k=n-dim;out=np.zeros((n,)*k,np.int64);inds=tuple(range(n))
    for A in combinations(inds,k):
        comp=[i for i in inds if i not in A];det=int(nmod_mat(rows[:,comp].tolist(),P).det())
        sg=(-1)**sum(i-j for j,i in enumerate(A));val=det*sg%P
        for per in permutations(A):out[per]=(-1)**sum(x>y for i,y in enumerate(per) for x in per[:i])*val%P
    return out
@cache
def index(n,pattern):
    d=max(x for q in pattern for x in q)+1;grid=np.indices((n,)*d)
    return [tuple(grid[x] for x in v) for v in pattern]
def values(n,nu,V,s,Y,shift):
    a,b,z=V[:3];z=(z+shift[0]*a+shift[1]*b)%P
    mom=np.stack([0*a+1,a*a*s%P,a*b*s%P,b*b*s%P]);cols=[sum(d>=j for d in nu) for j in (1,2)]
    U,W=[star(np.vstack((mom,Y[:q]))) for q in cols];xz=s*a*z%P;wz=s*b*z%P;tz=s*z*z%P
    H=(xz[:,None]*wz[None,:]-wz[:,None]*xz[None,:])%P
    tables=(U,W,H,tz);menu=patterns(tuple(t.ndim for t in tables));out=[]
    for pp in menu:
        v=1
        for tb,ix in zip(tables,index(n,pp)):v=v*tb[ix]%P
        out.append(int(v.sum())%P)
    return out,menu
def direct(V,s,Y):
    a,b,z=V[:3];p=[s*a*a%P,s*a*b%P,s*b*b%P];u=[s*a*z%P,s*b*z%P,s*z*z%P]
    A=np.stack(p+list(Y[:4]));B=np.stack(p+u+list(Y[:1]))
    return int(nmod_mat((A@B.T%P).tolist(),P).det())
def run(save):
    ss=json.loads((ROOT/'scalar-ogr-sampling.json').read_bytes())['rows'];out=[]
    for n in (8,9):
        row=next(v for v in ss if v['n']==n);st,g=row['sites'][0][:2];pts=[z[2] for z in row['sites'][:10]];F,s=fixtures(n,st,g,pts,5)
        for nu in ((2,1,1,1),(2,2,1)):
            A=[];delta=[];dv=[];samples=0;menu=[];prime=P
            for t,frames in zip(pts,F):
                for k,V in enumerate(frames):
                    rng=random.Random(73421+17*t+k+101*n);Y=np.array([[rng.randint(-13,13) for i in range(n-1)] for j in range(4)],np.int64);Y=np.hstack([Y,-Y.sum(axis=1)[:,None]])%P
                    base,menu=values(n,nu,V,s,Y,(0,0));A.append(base);samples+=1
                    for sh in ((2,3),(-4,1),(1,-2)):
                        vals,_=values(n,nu,V,s,Y,sh);delta.append([(x-y)%P for x,y in zip(vals,base)])
                    if nu==(2,1,1,1):
                        q=direct(V,s,Y);vv=V.copy();vv[2]=(V[2]+3*V[1]-2*V[0])%P;assert q==direct(vv,s,Y);dv.append(q)
            X=nmod_mat(delta,P);K,k0=X.nullspace();Z=nmod_mat(A,P);Y=Z*K;rank=int(Y.rank())
            rA=int(nmod_mat(A+delta,P).rank());rd=int(X.rank());assert rank==rA-rd
            short=None
            for c in range(k0):
                if any(Y[i,c] for i in range(Y.nrows())):
                    v=[int(K[i,c]) for i in range(K.nrows())];scale=next(x for x in v if x);v=[(x*pow(scale,-1,P)+P//2)%P-P//2 for x in v];short=v;break
            out.append(dict(n=n,normal=nu,patterns=menu,samples=samples,unconstrained_sample_rank=rA,translation_rank=rd,surviving_sample_rank=rank,first_kernel_vector=short,direct_samples=dv[:6]))
            print(n,nu,len(menu),rA,rd,rank,dv[:2],flush=True)
    z=dict(input_sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),ROOT/'flag_ogr_sampling.py',ROOT/'scalar-ogr-sampling.json')},prime=P,rows=out)
    if save:(ROOT/'fifth-jet-contractions.json').write_text(json.dumps(z,separators=(',',':'))+'\n',encoding='ascii')
if __name__=='__main__':run('--save' in sys.argv)
