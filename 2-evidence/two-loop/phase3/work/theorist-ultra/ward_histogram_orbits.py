"""Joint coefficient ranks for arbitrary priced seven-leg occupation histograms."""
from ward_histogram_capacity import *
import random

def menu(w,rank,adaptive):
    if not adaptive:return {h:(c,'H4') for c,h in offers(w,rank,['0','246'])}
    f=ROOT/'simplex-adaptive-anchor-price-0246.json'
    hists={}
    for ww,rr,h,c,k,q,n,anchor in json.loads(f.read_bytes())['rows']:
        if ww==w and rr==rank:
            key=tuple(h)
            if key not in hists or (c,anchor)<hists[key]:hists[key]=c,anchor
    return hists

def seed_matrix(degrees,hist):
    col=list(hist);initial=[]
    for d in degrees:
        s=sorted(range(7),key=lambda k:-col[k])[:d]
        if (s and min(col[k] for k in s)<=0):return None
        initial.append(sum(1<<j for j in s))
        for k in s:col[k]-=1
    return initial if not any(col) else None

@lru_cache(None)
def indices(m):return tuple(j for j in range(7) if m>>j&1)

def random_rows(sh,hs,num,rng,seed):
    comp=tuple(8-x for x in reversed(sh))
    degrees=[1+sum(x>j for x in comp) for j in range(8)]
    active=[];weights=[]
    for h in hs:
        sz=capacity(sh,h)
        initial=seed_matrix(degrees,h)
        assert bool(sz)==(initial is not None),(sh,h,sz,initial)
        if sz:
            active.append((h,initial))
            weights.append(min(sz**0.55,max(4,dimension(sh))**0.55))
    if not active:return []
    ran=random.Random(seed);ans=[]
    for h,proto in ran.choices(active,weights,k=num):
        t=proto.copy()
        for _ in range(45):
            x,y=ran.sample(range(8),2)
            u,v=t[x]&~t[y],t[y]&~t[x]
            if u and v:
                switch=(1<<ran.choice(indices(u)))|(1<<ran.choice(indices(v)))
                t[x]^=switch;t[y]^=switch
        order=ran.sample(range(7),7)
        t=[sum(1<<order[j] for j in indices(m)) for m in t]
        assert sorted(sum(m>>j&1 for m in t) for j in range(7))==list(h)
        ans.append(t)
    return ans

def rank_hist(sh,hs,p,mix=6,extra=5,seed=0):
    comp=tuple(8-x for x in reversed(sh));d=dimension(sh)
    reps=transforms(p);mult=multiplicities(comp,p)
    n=min(d,max((m+len(reps[t][0])-1)//len(reps[t][0]) for t,m in mult.items())+extra)
    nb=n+extra
    rng=np.random.default_rng(12953+seed)
    sample=random_rows(sh,hs,nb*mix,rng,91571+seed)
    if not sample:return dict(dimension=d,total_rank=0,reason='no feasible target')
    T=tables(p,n,rng);Y=np.zeros((720,nb,n),np.int64)
    for j,sets in enumerate(sample):
        a=rng.integers(1,p)
        for m in sets:a=a*T[m]%p
        Y[:,j//mix]+=a
    Y%=p
    assert 720*(p-1)**2<2**53
    A=Y.reshape(720,-1).astype(np.float64);blocks={}
    for t,m in mult.items():
        if not m:continue
        rep=reps[t];f=rep.shape[1]
        dd=rep.transpose((1,2,0)).reshape(f*f,720).astype(np.float64)
        mat=np.rint(dd@A).astype(np.int64)%p
        mat=mat.reshape(f,f,nb,n).transpose(2,0,3,1).reshape(nb*f,n*f)
        rank=int(nmod_mat(mat.tolist(),p).rank())
        assert rank<=m,(sh,t,rank,m)
        blocks[str(t)]=[f,m,rank]
    return dict(dimension=d,seed_offset=seed,samples=n,mix=mix,extra=extra,blocks=blocks,
                total_rank=sum(f*r for f,m,r in blocks.values()))

def main(w,r,p,offset,save):
    adaptive='--fixed' not in sys.argv
    fees=menu(w,r,adaptive);seq=sorted((v[0],h) for h,v in fees.items())
    D=20-2*w;ss=[tuple(reversed(x)) for x in combinations_with_replacement(range(9),5) if sum(x)==D]
    limits=[]
    for sh in ss:
        amt=0
        for j,(_,h) in enumerate(seq):
            amt+=capacity(sh,h)
            if amt>=dimension(sh):break
        else:raise ValueError('total target too small')
        limits.append((j,sh))
    lo=max(limits)[0]
    m=min(len(seq)-1,lo+offset);hs=[h for _,h in seq[:m+1]]
    if '--preview' in sys.argv:
        print(w,r,lo+1,len(seq),seq[lo],[(j-lo,round(v/1e9,5),h) for j,(v,h) in enumerate(seq) if lo<=j<=lo+6]);return
    name='adaptive' if adaptive else 'fixed'
    f=ROOT/f'ward-histogram-{name}-w{w}-r{r}-n{m+1}-p{p}.json'
    prior=json.loads(f.read_bytes())['results'] if f.exists() else {}
    st=monotonic()
    def option(nm,d):return int(sys.argv[sys.argv.index(nm)+1]) if nm in sys.argv else d
    print('start',w,r,'histograms',m+1,'price',seq[m][0],'capacity floor',seq[lo][0],flush=True)
    for sh in sorted(ss,key=lambda s:(-dict((b,a) for a,b in limits)[s],dimension(s))):
        key=','.join(map(str,sh));d=dimension(sh)
        if d>option('--cap',100000) or (key in prior and (prior[key]['total_rank']==d or '--retry' not in sys.argv)):continue
        v=rank_hist(sh,hs,p,option('--mix',6),option('--extra',5),option('--seed',0))
        if key not in prior or v['total_rank']>=prior[key]['total_rank']:prior[key]=v
        if save:
            pinfiles=[Path(__file__).name,'ward_histogram_capacity.py','ward_three_graviton_orbits.py','ward_simplex_six_group.py','ward_simplex_representations.py','ward_three_gravitons.py']
            pinfiles+=['simplex-adaptive-anchor-price-0246.json'] if adaptive else ['simplex-histogram-price-0.json','simplex-histogram-price-246.json']
            pins={s:hashlib.sha256((ROOT/s).read_bytes()).hexdigest() for s in pinfiles}
            record=dict(weight=w,rank_pricing=r,prime=p,capacity_floor=seq[lo][0],tariff=seq[m][0],histograms=[[h,*fees[h]] for h in hs],input_sha256=pins,results=prior)
            f.write_text(json.dumps(record,indent=2)+'\n',encoding='ascii')
        print(sh,v['total_rank'],d,'seconds',round(monotonic()-st,1),flush=True)
        if '--fail-fast' in sys.argv and v['total_rank']<d:break
if __name__=='__main__':main(*(int(x) for x in sys.argv[1:5]),'--save' in sys.argv)

