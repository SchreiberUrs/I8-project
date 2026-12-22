"""Global nine-leg kernel from the preceding cubic merger on eight-leg positive one-forms."""
from B9_raw_jet import *
def binary1():
    code=W/'B9OneMass.cs';exe=root/'B9OneMass.exe'
    if not exe.is_file() or exe.stat().st_mtime<code.stat().st_mtime:
        cc=Path(os.environ['WINDIR'])/'Microsoft.NET/Framework64/v4.0.30319/csc.exe'
        subprocess.run([cc,'/nologo','/optimize+','/out:'+str(exe),str(code)],cwd=root,env=environment(),check=True)
    return exe
def graphs(N):
    m=8;r=Random(51229);look={s:i for i,s in enumerate(edges(m))};out=[];seen=set()
    while len(out)<N:
        e=sorted(r.sample(range(m),2));de=[2]*m
        for _ in range(5):de[r.randrange(m)]+=1
        rem=[n-int(i<5) for i,n in enumerate(de)]
        if max(rem)>4:continue
        g=[]
        for left in range(4,0,-1):
            s=[i for i,z in enumerate(rem) if z==left];c=[i for i,z in enumerate(rem) if 0<z<left];r.shuffle(c)
            if len(s)>4 or len(s)+len(c)<4:break
            x=tuple(sorted(s+c[:4-len(s)]));g.append(look[x])
            for i in x:rem[i]-=1
        if any(rem):continue
        key=tuple(sorted(g)+e)
        if key not in seen:seen.add(key);out.append(key)
    return out
def measure(f,gs,tag):
    h=np.asarray(f.H);c=np.asarray(f.c);n=f.n;X=f.k.reshape(9,4,n);m=8
    children=list(combinations(range(9),2));eta=[];inp=root/(tag+'-parents.bin');res=root/(tag+'-values.bin')
    with inp.open('wb') as stream:
        stream.write(struct.pack('<3i',len(children),n,len(edges(m))));stream.write(np.asarray(edges(m),dtype='<i4').tobytes())
        for i,j in children:
            rest=[k for k in range(9) if k not in (i,j)]
            hh=np.vstack((h[i]+h[j],h[rest]));cc=np.r_[c[i]+c[j],c[rest]]
            xx=np.concatenate(((X[i]+X[j])[None,:,:],X[rest]),axis=0)
            d=np.einsum('ijk,lj->ilk',xx,hh)%P;mass=(d+d.transpose(1,0,2))%P
            eta.append((h[i]@X[j]+h[j]@X[i])%P)
            for a in (dettab(hh.tolist(),4,m),dettab([tuple(y)+(int(v),) for y,v in zip(hh.tolist(),cc)],5,m),mass):
                stream.write(np.asarray(a,dtype='<i4').tobytes())
    gp=save_graphs(gs,tag);subprocess.run([binary1(),inp,gp,res],cwd=root,env=environment(),check=True)
    raw=res.read_bytes();assert struct.unpack('<3i',raw[:12])==(len(children),len(gs),n)
    v=np.frombuffer(raw[12:],dtype='<u2').astype(np.int64).reshape(len(children),len(gs),n)
    A=np.einsum('ik,igj->gkj',np.asarray(eta),v);A=(A-A.transpose(0,2,1))%P
    a,b=np.triu_indices(n,1);out=A[:,a,b];hard,s=f.constraints(out)
    assert not hard.any() and not s.any()
    return out
def main():
    size=int(sys.argv[1]) if len(sys.argv)>1 else 270;G=graphs(size);seeds=[19173,19241];vv=[]
    for seed in seeds:
        f=Frame(9,seed);v=measure(f,G,f'B9-eight-kernel-{seed}-{size}');vv.append(v)
    V=np.hstack(vv);_,piv=pivot(nm(V.T));_,cols=pivot(nm(V[piv]));det=int(nm(V[piv][:,cols]).det());assert det
    print('eight to nine rank lower bound',len(piv),'minor',det,flush=True)
    f=W/'B9-firstjet-closed.json';f.write_text(json.dumps(dict(rank=len(piv),minor_mod1009=det,mass_graphs=[G[i] for i in piv],
        graph_pivots=piv,eval_pivots=cols,seeds=seeds,size=size,inputs={t.name:sha256(t.read_bytes()).hexdigest() for t in
        (Path(__file__),W/'B9OneMass.cs',W/'B9_hard_jet_ceiling.py')}),separators=(',',':'))+'\n')
    print(sha256(f.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':main()
