"""Exact Ward coverage with separately priced distinguished hard grade and six spatial occupation grades."""
from ward_histogram_orbits import *
from collections import Counter

@lru_cache(None)
def fees(w,r):
    out={}
    for ww,rr,h,m,p,*v in json.loads((ROOT/'simplex-triplet-image-price.json').read_bytes())['rows']:
        if (ww,rr)==(w,r):out[tuple(h)+(m,)]=p
    return out

def capsplit(sh,h):
    return capacity(sh,tuple(sorted(h)))*h.count(h[-1])//7

def draw(sh,hs,n,seed):
    comp=tuple(8-v for v in reversed(sh));degrees=[1+sum(v>j for v in comp) for j in range(8)]
    pool=[];weight=[]
    for h in hs:
        size=capsplit(sh,h)
        a=seed_matrix(degrees,h)
        assert bool(size)==(a is not None)
        if size:
            pool.append((h,a));weight.append(min(size**0.55,max(dimension(sh),4)**0.55))
    if not pool:return []
    ran=random.Random(seed);ans=[]
    for h,a in ran.choices(pool,weights=weight,k=n):
        t=a.copy()
        for _ in range(40):
            i,j=ran.sample(range(8),2)
            left=t[i]&~t[j];right=t[j]&~t[i]
            if left and right:
                both=(1<<ran.choice(indices(left)))|(1<<ran.choice(indices(right)))
                t[i]^=both;t[j]^=both
        order=ran.sample(range(6),6)+[6]
        t=[sum(1<<order[j] for j in indices(m)) for m in t]
        degrees_out=[sum(m>>j&1 for m in t) for j in range(7)]
        assert tuple(sorted(degrees_out[:6]))+(degrees_out[-1],)==h
        ans.append(t)
    return ans

def probe(sh,hs,p,mix,extra,seed):
    nu=tuple(8-v for v in reversed(sh));d=dimension(sh)
    reps=transforms(p);mult=multiplicities(nu,p)
    n=min(d,max((m+len(reps[t][0])-1)//len(reps[t][0]) for t,m in mult.items())+extra)
    nb=n+extra
    rng=np.random.default_rng(11969+seed);sample=draw(sh,hs,nb*mix,18311+seed)
    if not sample:return dict(dimension=d,total_rank=0,reason='no feasible target')
    table=tables(p,n,rng);Y=np.zeros((720,nb,n),np.int64)
    for j,sets in enumerate(sample):
        a=rng.integers(1,p)
        for m in sets:a=a*table[m]%p
        Y[:,j//mix]+=a
    Y%=p
    assert 720*(p-1)**2<2**53
    coeff=Y.reshape(720,-1).astype(np.float64);blocks={}
    for t,m in mult.items():
        if not m:continue
        rep=reps[t];k=rep.shape[1]
        dual=rep.transpose(1,2,0).reshape(k*k,720).astype(np.float64)
        mat=np.rint(dual@coeff).astype(np.int64)%p
        mat=mat.reshape(k,k,nb,n).transpose(2,0,3,1).reshape(nb*k,n*k)
        rank=int(nmod_mat(mat.tolist(),p).rank());assert rank<=m
        blocks[str(t)]=[k,m,rank]
    return dict(dimension=d,total_rank=sum(k*v for k,m,v in blocks.values()),seed=seed,mix=mix,extra=extra,blocks=blocks)

@lru_cache(None)
def queue(w,r):
    F=fees(w,r);seq=sorted((p,h) for h,p in F.items());limit=[]
    for v in combinations_with_replacement(range(9),5):
        if sum(v)!=20-2*w:continue
        sh=tuple(reversed(v));total=0
        for j,(price,h) in enumerate(seq):
            total+=capsplit(sh,h)
            if total>=dimension(sh):break
        else:raise ValueError(sh)
        limit.append((j,sh))
    return seq,limit

def verify(w,r,p,offset,save):
    seq,limit=queue(w,r);lo=max(limit)[0];j=min(len(seq)-1,lo+offset);hs=[h for c,h in seq[:j+1]]
    if '--preview' in sys.argv:
        print(w,r,'dimension floor',lo+1,'of',len(seq),seq[lo],flush=True);return False
    fn=ROOT/f'ward-split-w{w}-r{r}-n{j+1}-p{p}.json'
    prior=json.loads(fn.read_bytes())['results'] if fn.exists() else {}
    st=monotonic()
    def opt(nm,d):return int(sys.argv[sys.argv.index(nm)+1]) if nm in sys.argv else d
    for h,sh in sorted(limit,key=lambda u:(-u[0],dimension(u[1]))):
        k=','.join(map(str,sh));d=dimension(sh)
        if k in prior and (prior[k]['total_rank']==d or '--retry' not in sys.argv):continue
        val=probe(sh,hs,p,opt('--mix',6),opt('--extra',5),opt('--seed',0))
        if k not in prior or prior[k]['total_rank']<=val['total_rank']:prior[k]=val
        if save:
            names=(Path(__file__).name,'ward_histogram_orbits.py','ward_histogram_capacity.py','ward_three_graviton_orbits.py','ward_simplex_six_group.py','ward_three_gravitons.py','ward_simplex_representations.py','simplex-triplet-image-price.json')
            pins={s:hashlib.sha256((ROOT/s).read_bytes()).hexdigest() for s in names}
            rec=dict(weight=w,pricing_rank=r,prime=p,dimension_floor=seq[lo][0],tariff=seq[j][0],input_sha256=pins,
                     spatial_six_and_seventh=[[list(h),cost] for cost,h in seq[:j+1]],results=prior)
            fn.write_text(json.dumps(rec,indent=2)+'\n',encoding='ascii')
        if val['total_rank']!=d:
            print('residual',w,r,j+1,sh,val['total_rank'],d,flush=True)
            if '--fail-fast' in sys.argv:break
    ok=len(prior)==len(limit) and all(x['total_rank']==x['dimension'] for x in prior.values())
    print('coverage',w,r,j+1,sum(x['total_rank']==x['dimension'] for x in prior.values()),'of',len(limit),'tariff',seq[j][0],'seconds',round(monotonic()-st,1),flush=True)
    return ok
if __name__=='__main__':verify(*(int(x) for x in sys.argv[1:5]),'--save' in sys.argv)

