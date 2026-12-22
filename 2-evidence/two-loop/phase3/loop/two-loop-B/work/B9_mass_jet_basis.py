"""Manifest global horizontal height-one two-forms; disjoint mass edges also satisfy the shear trace."""
from B9_raw_jet import *
def gen(m,N,seed,same=False):
    rng=Random(seed);out=[];seen=set();look={e:i for i,e in enumerate(edges(m))};d=m-5
    while len(out)<N:
        if same:
            i,j,k=rng.sample(range(m),3);e,f=(i,j),(i,k);common=i
        else:
            i,j,k,l=rng.sample(range(m),4);e,f=(i,j),(k,l);common=-1
        e=tuple(sorted(e));f=tuple(sorted(f));e,f=sorted([e,f])
        deg=[2-int(w==common) for w in range(m)]
        for _ in range(5+4*d-sum(deg)):deg[rng.randrange(m)]+=1
        rem=[z-int(w<5) for w,z in enumerate(deg)]
        if min(rem)<0 or max(rem)>d:continue
        graph=[]
        for left in range(d,0,-1):
            pick=[i for i,x in enumerate(rem) if x==left]
            if len(pick)>4:break
            can=[i for i,x in enumerate(rem) if 0<x<left];rng.shuffle(can)
            if len(can)+len(pick)<4:break
            part=tuple(sorted(pick+can[:4-len(pick)]));graph.append(look[part])
            for i in part:rem[i]-=1
        if any(rem):continue
        g=tuple(sorted(graph))+e+f
        if g not in seen:out.append(g);seen.add(g)
    return out
def expanded(G):
    return [g[:-4]+x+y for g in G for x in (g[-4:-2],g[-4:-2][::-1]) for y in (g[-2:],g[-2:][::-1])]
def main():
    m=9;size=int(sys.argv[1]);share=int(sys.argv[2]);seed=int(sys.argv[3]) if len(sys.argv)>3 else 0
    g0=gen(m,size,45510+seed);g1=gen(m,share,45511+seed,True);gs=g0+g1
    tag=f'B9-mass-{size}-{share}-{seed}';gp=save_graphs(expanded(gs),tag)
    fs=[Frame(m,s) for s in (19173,19241,19319)];exe=binary();now=monotonic()
    vals=[];cons=[]
    for f in fs:
        v=f.run(exe,gp,tag).reshape(len(gs),4,-1).sum(axis=1)%P;vals.append(v)
        hard,s=f.constraints(v);assert not hard.any() and not s[:size].any()
        cons.append(s);print('mass fibre',len(gs),round(monotonic()-now,1),flush=True)
    a=np.hstack(vals);r,chosen=pivot(nm(a.T));n=len(chosen);t=sum(i<size for i in chosen)
    print('disjoint rank',t,'joint rank',n,flush=True)
    take=[gs[i] for i in chosen];sel=save_graphs(expanded(take),tag+'-selected')
    shears=[s[chosen] for s in cons];rank=nm(np.hstack(shears)).rank()
    for j in range(30):
        f=Frame(m,19713+11*j);v=f.run(exe,sel,tag+'-selected').reshape(n,4,-1).sum(axis=1)%P
        h,s=f.constraints(v);assert not h.any() and not s[:t].any()
        shears.append(s);r1=nm(np.hstack(shears)).rank()
        if r1!=rank:print('shear',j,r1,flush=True);rank=r1
        if j>=6 and t+rank==n:break
    print('final shear',rank,'kernel cap',n-rank,'disjoint',t,flush=True)
    out=W/(tag+'.json');out.write_text(json.dumps(dict(m=9,prime=P,disjoint=t,horizontal=n,shear_rank=rank,
        graphs=take,chosen=chosen,holdout=j+1,seeds=[19173,19241,19319],inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in
        [Path(__file__),W/'B9_raw_jet.py',W/'B9RawJet.cs']}),separators=(',',':'))+'\n')
    print(sha256(out.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':main()
