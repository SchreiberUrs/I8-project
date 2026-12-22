"""Direct grade tests restricted to the orthogonal label types present in horizontal jets.

The fibre matrices use the exact quadratic SO(5) Casimir of the residual
metric at a conserving site. Distinct determinant extensions at the same
SO(5) type cannot be separated by this operator and are retained together.
"""
from functools import cache
from itertools import combinations
from math import prod
from random import Random
from time import process_time,perf_counter
from hashlib import sha256
import argparse,json
from cyclic_nine_grades import np,nmod_mat,draw,seed_table
from generic_nine_grades import fixture
from all_ward_menus import costs,shapes,dimension,COST,ULTRA,BothMenus,read,check_stop

def sopair(b):
    b=list(b)
    if len(b)>2:
        m=5-len(b)
        b=[v-(j>=m) for j,v in enumerate(b)];b=[v for v in b if v]
    assert len(b)<=2
    return tuple(b+[0]*(2-len(b)))

def casimir(b):
    a,c=sopair(b);return a*(a+3)+c*(c+1)

def diagonal(R,w,p):
    out=[];g=[]
    for v in R.copy():
        for x,k in zip(out,g):
            v=(v-int((v*np.array(w)%p)@x%p)*pow(k,-1,p)*x)%p
        k=int((v*np.array(w)%p)@v%p)
        if not k:return None,None
        out.append(v);g.append(k)
    Q=np.asarray(out);assert np.array_equal((Q*np.array(w)%p)@Q.T%p,np.diag(g))
    return Q,g

def tableau(sh):
    heights=[sum(v>i for v in sh) for i in range(sh[0])]
    out=[]
    def make(seq):
        if len(seq)==len(heights):out.append(tuple(sum(1<<u for u in col) for col in seq));return
        for t in combinations(range(5),heights[len(seq)]):
            if not seq or all(a<=b for a,b in zip(seq[-1],t)):make(seq+[t])
    make([]);assert len(out)==dimension(sh)
    return np.asarray(out,dtype=np.int16).reshape(len(out),len(heights))

def minors(F,p):
    n=len(F);M=np.ones((32,n),np.int64)
    for h in range(1,6):
        for ix in combinations(range(5),h):
            m=sum(1<<v for v in ix);val=np.zeros(n,np.int64)
            for j,v in enumerate(reversed(ix)):val+=(-1)**j*(F[:,h-1,v]*M[m^(1<<v)]%p)
            M[m]=val%p
    return M

def product_rows(arr,p,n,m):
    out=np.ones((n,m),np.int64)
    for x in arr:out=out*x%p
    return out

def harmonic(sh,g,F,p,labels):
    small=tuple(v-sh[-1] for v in sh);T=tableau(small);M=minors(F,p)
    n=len(T);nf=len(F);k=T.shape[1];orig=[M[T[:,j]] for j in range(k)]
    pts=product_rows(orig,p,n,nf);act=np.zeros_like(pts)
    for i,j in combinations(range(5),2):
        der=[];mult=[]
        for masks in T.T:
            iyes=(masks>>i)&1;jyes=(masks>>j)&1;occ=iyes!=jyes
            targets=np.where(occ,masks^(1<<i)^(1<<j),masks)
            sign=np.array([(-1)**((int(m)&((1<<j)-(1<<(i+1)))).bit_count()) for m in masks],np.int64)
            factor=np.where(jyes,g[i],-g[j])*occ*sign
            der.append(factor[:,None]*M[targets]%p);mult.append(occ)
        if mult:act+=np.sum(mult,axis=0)[:,None]*pts
        for a,b in combinations(range(k),2):
            parts=[(der[t] if t in (a,b) else orig[t]) for t in range(k)]
            act-=2*pow(g[i]*g[j]%p,-1,p)*product_rows(parts,p,n,nf)%p
        act%=p
    P=nmod_mat(pts.tolist(),p);rr,rk=P.rref();assert rk==n
    piv=[next(i for i in range(nf) if rr[j,i]) for j in range(n)]
    P0=nmod_mat(pts[:,piv].tolist(),p);D=nmod_mat(act[:,piv].tolist(),p);A=P0.solve(D)
    assert D*P0.inv()*P==nmod_mat(act.tolist(),p)
    dims={}
    for b,m,old in labels:
        u,v=sopair(b);dim=(2*u+3)*(2*v+1)*(u-v+1)*(u+v+2)//6
        dims[casimir(b)]=dims.get(casimir(b),0)+m*dim
    assert sum(dims.values())==n
    spaces={}
    for c,d in dims.items():
        mat=A-nmod_mat(np.diag(np.full(n,c,np.int64)).tolist(),p)
        bas,mul=mat.nullspace();assert mul==d,(sh,c,mul,d)
        spaces[c]=np.asarray(bas.tolist(),np.int64)[:,:mul]
    assert nmod_mat(np.hstack(list(spaces.values())).tolist(),p).rank()==n
    return piv,spaces

def direct(sh,hs,p,seed,labels,mix,extra,mode):
    d=dimension(sh);assert d<=650
    rng=np.random.default_rng(49843+d+seed);rnd=Random(38671+d+seed)
    if mode=='root':
        R=np.hstack([np.eye(5,dtype=np.int64),-np.ones((5,1),np.int64),np.zeros((5,1),np.int64)])
        w=[1]*7;Q,g=diagonal(R,w,p);L=np.ones((1,7),np.int64)
    else:
        for attempt in range(15):
            L,R,slopes,w=fixture(p,seed+attempt);Q,g=diagonal(R,w,p)
            if Q is not None:break
    assert Q is not None
    F=rng.integers(0,p,(d+extra,5,5),dtype=np.int64);M=minors(F,p)
    F=F[M[31]!=0];assert len(F)>=d
    piv,spaces=harmonic(sh,g,F,p,labels);F=F[piv];M=minors(F,p)
    norm=np.array([pow(int(z),-sh[-1],p) for z in M[31]],np.int64)
    V=F@Q%p;nleg=Q.shape[1];base=L.shape[0];T=np.zeros((1<<nleg,d),np.int64)
    for ix in combinations(range(nleg),base):
        T[sum(1<<u for u in ix)]=int(nmod_mat(L[:,ix].tolist(),p).det())
    for h in range(1,6):
        for ix in combinations(range(nleg),h+base):
            m=sum(1<<v for v in ix)
            for j,x in enumerate(reversed(ix)):T[m]+=(-1)**j*(V[:,h-1,x]*T[m^(1<<x)]%p)
            T[m]%=p
    if mode=='root':
        from ward_split_histograms import draw as rooted_draw
        sample=rooted_draw(sh,hs,(d+extra*2)*mix,seed+1023)
        # Complement each occupied seven-leg mask and reverse flavour order.
        # On the simplex the compulsory hole row is constant on the six soft
        # slots and has a nonzero seventh entry, removable by leg scaling.
        sample=iter([tuple(127^v for v in reversed(row)) for row in sample])
        def row_sample():return next(sample,None)
    else:
        deg=[2+sum(u>j for u in sh) for j in range(8)]
        proto=[(h,x) for h in hs if (x:=seed_table(deg,h)) is not None]
        if not proto:return {},0
        def row_sample():
            h,x=rnd.choice(proto);masks=draw(x,rnd)
            assert tuple(sorted(sum((m>>j)&1 for m in masks) for j in range(9)))==tuple(h)
            return masks
    arr=[]
    for k in range(d+extra*2):
        if k%20==0:check_stop()
        acc=np.zeros(d,np.int64)
        for j in range(mix):
            masks=row_sample()
            if masks is None:return {},0
            y=int(rng.integers(1,p))
            for t in masks:y=y*T[t]%p
            acc+=y
        arr.append(acc%p*norm%p)
    rows=np.array(arr);rank=int(nmod_mat(rows.tolist(),p).rank())
    horiz=read(ULTRA/'horizontal-label-intervals.json')['rows'][-1]['rows']
    nus=sorted({tuple(nu) for nu,b,L,U,intervals in horiz if U})
    complete={};byspace={};pieces={c:(rows@e)%p for c,e in spaces.items()}
    assert d*(p-1)**2<2**62
    def rk(allowed):
        if allowed not in byspace:
            block=np.hstack([pieces[c] for c in allowed])
            byspace[allowed]=[int(nmod_mat(block.tolist(),p).rank()),block.shape[1]]
        return byspace[allowed]
    @cache
    def maximal(allowed):
        if not allowed:return ((),)
        if rk(allowed)[0]==rk(allowed)[1]:return (allowed,)
        found=set()
        for j in range(len(allowed)):found.update(maximal(allowed[:j]+allowed[j+1:]))
        return tuple(sorted(s for s in found if not any(set(s)<set(t) for t in found)))
    for nu in nus:
        allowed=tuple(sorted({casimir(b) for b,m,o in labels if any(tuple(u)==nu and bp==b and U for u,bp,L,U,ii in horiz)}))
        if not allowed:continue
        rank0,dim0=rk(allowed)
        complete[','.join(map(str,nu))]=dict(allowed=allowed,rank=rank0,dimension=dim0,
                                             independent=maximal(allowed))
    return complete,rank

def main():
    z=argparse.ArgumentParser();z.add_argument('w',type=int);z.add_argument('r',type=int);z.add_argument('cap',type=float)
    z.add_argument('--mode',choices=('nine','root'),default='nine');z.add_argument('--profile',default='seeded-ward-profiles');z.add_argument('--only',required=True)
    z.add_argument('--p',default=65521,type=int);z.add_argument('--seed',default=407,type=int)
    z.add_argument('--mix',default=12,type=int);z.add_argument('--extra',default=12,type=int);arg=z.parse_args()
    check_stop();t=process_time();m=BothMenus();v=read(COST/(arg.profile+'.json'))['effective_prices'];nine,root=costs(m,v)
    ds=root if arg.mode=='root' else nine
    hs=sorted(h for (w,h),fees in ds.items() if w==arg.w and fees[arg.r-3]<=arg.cap)
    assert hs;price=max(ds[arg.w,h][arg.r-3] for h in hs)
    menu=sha256(json.dumps(hs).encode()).hexdigest()[:12]
    data=read(COST/'partial-shape-capacity.json')['rows']
    kind='-root' if arg.mode=='root' else ''
    dest=COST/f'jet-grade{kind}-{arg.w}-{menu}-p{arg.p}.json'
    out=read(dest) if dest.exists() else dict(w=arg.w,mode=arg.mode,menu=hs,p=arg.p,results={})
    oldcpu=out.get('cpu_s',0)
    for name in arg.only.split('/'):
        sh=tuple(map(int,name.split(',')));d=dimension(sh);labels=next(x['labels'] for x in data if tuple(x['shape'])==sh)
        assert sum(sh)==20-2*arg.w
        y,rank=direct(sh,hs,arg.p,arg.seed,labels,arg.mix,arg.extra,arg.mode)
        before=out['results'].get(name,{});nu0=before.get('blocks',{})
        for nu,q in y.items():
            if nu not in nu0:nu0[nu]=q
            else:
                prev=nu0[nu];assert list(prev['allowed'])==list(q['allowed']) and prev['dimension']==q['dimension']
                groups={tuple(t) for t in list(q['independent'])+list(prev.get('independent',[]))}
                prev['independent']=sorted(t for t in groups if not any(set(t)<set(u) for u in groups))
                prev['rank']=max(prev['rank'],q['rank'])
        out['results'][name]=dict(blocks=nu0,rank=max(rank,before.get('rank',0)),dimension=d)
        out.update(profile=arg.profile,price=price,seed=arg.seed,extra=arg.extra,mix=arg.mix,cpu_s=oldcpu+process_time()-t)
        check_stop();dest.write_text(json.dumps(out,separators=(',',':'))+'\n','ascii')
        print(name,rank,d,'jet tests',{nu:(q['rank'],q['dimension']) for nu,q in y.items() if len(nu.split(','))==3},flush=True)
if __name__=='__main__':main()
