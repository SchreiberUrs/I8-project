"""All seven possible positions of a third negative extremal graviton, by sparse coordinate orbits."""
from ward_simplex_six_group import *
from ward_three_gravitons import dimension,signs
import hashlib

def tables(p,n,rng):
    flags=rng.integers(0,p,(n,5,6))
    flags[:,:,5]=-flags[:,:,:5].sum(axis=2)%p
    coords=np.zeros((128,n),np.int64)
    for mask in range(1,128):
        J=[j for j in range(7) if mask>>j&1];h=len(J)-1
        if h>5:continue
        for i,j in enumerate(J):
            I=J[:i]+J[i+1:]
            if 6 in I:continue
            v=0
            for perm,sg in signs(h):
                a=1
                for k,t in enumerate(perm):a=a*flags[:,k,I[t]]%p
                v=v+sg*a
            coords[mask]+=(-1)**i*v
    coords%=p
    out=np.zeros((128,720,n),np.int64)
    for a,g in enumerate(PERMS):
        inv=[g.index(i) for i in range(6)]+[6]
        for mask in range(1,128):
            seq=[inv[j] for j in range(7) if mask>>j&1]
            sig=(-1)**sum(x>y for j,x in enumerate(seq) for y in seq[j+1:])
            out[mask,a]=sig*coords[sum(1<<j for j in seq)]%p
    return out

def rows(heights,n,rng,mode):
    pool={}
    for a in (0,6):
        pool[a]=[np.array([m for m in range(1,128) if m>>a&1 and m.bit_count()==h+1]) for h in heights]
    # The last subset is determined by prescribed even parity at all seven legs.
    idx=max(range(8),key=lambda i:len(pool[6][i]))
    seq=[j for j in range(8) if j!=idx]
    out=[]
    for i in range(n):
        a=6 if mode=='last' or i%2 else 0
        for _ in range(20000):
            chosen=[int(rng.choice(pool[a][j])) for j in seq]
            last=0
            for m in chosen:last^=m
            if last>>a&1 and last.bit_count()==heights[idx]+1:break
        else:raise ValueError(('no sampled even row',heights,a))
        out.append(chosen+[last])
    return out

def test(shape,p,mode='all',mix=4,extra=5,seed=0):
    comp=tuple(8-v for v in reversed(shape))
    heights=[sum(x>j for x in comp) for j in range(8)]
    reps=transforms(p);mult=multiplicities(comp,p);d=dimension(comp)
    n=max((v+len(reps[t][0])-1)//len(reps[t][0]) for t,v in mult.items())+extra
    n=min(n,d);nb=n+extra
    rng=np.random.default_rng(23327+seed)
    T=tables(p,n,rng);sample=rows(heights,nb*mix,rng,mode)
    Y=np.zeros((720,nb,n),np.int64)
    for j,sets in enumerate(sample):
        a=rng.integers(1,p)
        for m in sets:a=a*T[m]%p
        Y[:,j//mix]+=a
    Y%=p
    # Dot products of integers below p are exact in binary64 at length 720.
    assert 720*(p-1)**2<2**53
    A=Y.reshape(720,-1).astype(np.float64);blocks={}
    for t,m in mult.items():
        if not m:continue
        rep=reps[t];f=rep.shape[1]
        dual=rep.transpose((1,2,0)).reshape(f*f,720).astype(np.float64)
        mat=np.rint(dual@A).astype(np.int64)%p
        mat=mat.reshape(f,f,nb,n).transpose(2,0,3,1).reshape(nb*f,n*f)
        rank=int(nmod_mat(mat.tolist(),p).rank())
        assert rank<=m,(shape,t,rank,m)
        blocks[str(t)]=[f,m,rank]
    total=sum(f*r for f,m,r in blocks.values())
    return dict(holes_shape=shape,coherent_shape=comp,dimension=d,seed_count=n,
                row_mixture=mix,seed_offset=seed,block_dimension_multiplicity_rank=blocks,total_rank=total)

def main(degree,p,save):
    mode='last' if '--last' in sys.argv else 'all'
    f=ROOT/f'ward-three-graviton-orbits-{degree}-{mode}-{p}.json'
    prior=json.loads(f.read_bytes())['results'] if f.exists() else {}
    st=monotonic()
    def option(name,default):return int(sys.argv[sys.argv.index(name)+1]) if name in sys.argv else default
    shapes0=[tuple(reversed(x)) for x in combinations_with_replacement(range(9),5) if sum(x)==degree]
    for sh in sorted(shapes0,key=dimension):
        key=','.join(map(str,sh));d=dimension(sh)
        if d>option('--cap',100000) or (key in prior and (prior[key]['total_rank']==d or '--retry' not in sys.argv)):continue
        v=test(sh,p,mode,option('--mix',4),option('--extra',5),option('--seed',0))
        if key not in prior or v['total_rank']>=prior[key]['total_rank']:prior[key]=v
        if save:
            pins={n:hashlib.sha256((ROOT/n).read_bytes()).hexdigest() for n in (Path(__file__).name,'ward_simplex_six_group.py','ward_three_gravitons.py','ward_simplex_representations.py')}
            f.write_text(json.dumps(dict(prime=p,degree=degree,third_slot=mode,source_sha256=pins,results=prior),indent=2)+'\n',encoding='ascii')
        print(sh,v['total_rank'],d,'seconds',round(monotonic()-st,1),flush=True)
if __name__=='__main__': main(int(sys.argv[1]),int(sys.argv[2]),'--save' in sys.argv)

