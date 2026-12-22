"""Positive, tilt-invariant ten-leg raw three-forms and exact finite-field evaluation minors."""
from B9_exact_parent_tools import *
from collections import Counter
def triple_graphs(n,seed=573922):
    m=10;r=Random(seed);quads={a:i for i,a in enumerate(edges(m))};fives={a:i for i,a in enumerate(combinations(range(m),5))}
    output=[];seen=set()
    while len(output)<n:
        tails=[r.randrange(m) for _ in range(3)]
        if r.randrange(4)==0:tails[-1]=tails[0]
        heads=[r.choice([i for i in range(m) if i!=t]) for t in tails]
        if len(set(zip(tails,heads)))<3:continue
        cnt=Counter(tails);d=[2-cnt[i]//2 for i in range(m)]
        for i in range(24-sum(d)):d[r.randrange(m)]+=1
        rem=[v-int(i<5)-heads.count(i) for i,v in enumerate(d)]
        if min(rem)<0 or max(rem)>4:continue
        es=[]
        for left in range(4,0,-1):
            forced=[i for i,v in enumerate(rem) if v==left];maybe=[i for i,v in enumerate(rem) if 0<v<left];r.shuffle(maybe)
            if len(forced)>4 or len(forced)+len(maybe)<4:break
            edge=tuple(sorted(forced+maybe[:4-len(forced)]));es.append(edge)
            for i in edge:rem[i]-=1
        if any(rem):continue
        dots=[v for tt in zip(tails,heads) for v in tt];marks=list(dict.fromkeys(dots));k=len(marks)
        un=[i for i in range(m) if i not in marks];allbr=[tuple(range(5))]+es
        profile=lambda i:tuple(j for j,s in enumerate(allbr) if i in s)
        if any(len(v)%2 and c>1 for v,c in Counter(profile(i) for i in un).items()):continue
        order=marks+sorted(un,key=profile);idx={v:i for i,v in enumerate(order)}
        frame=lambda e:tuple(sorted(idx[i] for i in e))
        g=tuple([k,fives[frame(range(5))]]+sorted(quads[frame(e)] for e in es)+[idx[z] for z in dots])
        if g not in seen:seen.add(g);output.append(g)
    return output
def ten_binary():
    src=W/'B9TenRaw.cs';dest=root/'B9TenRaw.exe'
    if not dest.exists() or dest.stat().st_mtime<src.stat().st_mtime:
        cc=Path(os.environ['WINDIR'])/'Microsoft.NET/Framework64/v4.0.30319/csc.exe'
        subprocess.run([cc,'/nologo','/unsafe','/optimize+','/out:'+str(dest),str(src)],cwd=root,env=environment(),check=True)
    return dest
def spec(s,lab):
    if lab==5:
        r=Random(973621+s);h=[tuple(r.randint(-9,9) for i in range(4)) for j in range(9)]
        h.append(tuple(-sum(t) for t in zip(*h)));c=[r.randint(-9,9) for j in range(9)];c.append(-sum(c))
        return h,c
    h=geometry(s);c=[0]*10;c[4+lab]=1;c[-1]=-1
    return h,c
def rawframe(h,c,tag):
    J=Jet(h,[0]*10,0,[0]*4);K,free=hard_basis(J)
    X=[]
    for i in range(10):
        for j in range(10):
            for u in J.non[i]:X.append(asmod(h[j][u]-h[i][u]*sum(a*b for a,b in zip(J.n[i],h[j]))))
    path=root/(tag+'-frame.bin')
    with path.open('wb') as f:
        for a in (dettab(h,4,10),dettab([z+(v,) for z,v in zip(h,c)],5,10),np.array(X),modmat(K)):
            z=np.asarray(a,dtype=np.int32)%P;z[z>P//2]-=P;f.write(z.astype('<i4').tobytes())
    return path,J
def native(h,c,g,tag):
    path,J=rawframe(h,c,tag);gp=save_graphs(g,tag);dst=root/(tag+'-out.bin')
    if not dst.is_file() or dst.stat().st_size!=8+5200*len(g):
        subprocess.run([ten_binary(),path,gp,dst],cwd=root,env=environment(),check=True)
    data=dst.read_bytes();assert struct.unpack('<2i',data[:8])==(len(g),2600)
    return np.frombuffer(data[8:],dtype='<u2').reshape(len(g),2600)
def main():
    n,s,lab=map(int,sys.argv[1:4]);seed=int(sys.argv[4]) if len(sys.argv)>4 else 573922
    g=triple_graphs(n,seed);h,c=spec(s,lab);tag=f'B9-ten-raw-{n}-{s}-{lab}-{seed}';m=native(h,c,g,tag)
    _,rr=pivot(nm(m.T));_,cc=pivot(nm(m[rr]));det=int(nm(m[rr][:,cc]).det());assert det
    print('rank',len(rr),'on',n,'minor',det,flush=True)
    f=W/(tag+'.json');f.write_text(json.dumps(dict(n=n,seed=seed,spectrum=s,label=lab,rank=len(rr),det=det,graphs=[g[j] for j in rr],rows=rr,cols=cc,
        inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),W/'B9TenRaw.cs')}),separators=(',',':'))+'\n')
if __name__=='__main__':main()

