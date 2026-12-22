"""Certify the entire global hard and shear dimensions of the positive nine-wave first-height family."""
from B9_raw_jet import *
from B9_trace_char import positive
from types import SimpleNamespace

def symbinary():
    code=W/'B9RawJet.cs';source=code.read_text(encoding='utf8')
    for a,b in [('class B9RawJet','class B9SymJet'),('n*(n-1)/2','n*(n+1)/2'),('A[w*dots+z]-A[z*dots+w]','A[w*dots+z]+A[z*dots+w]'),
                ('for(int j=i+1;j<n;j++)','for(int j=i;j<n;j++)')]:
        assert source.count(a)==1;source=source.replace(a,b)
    dst=root/'B9SymJet.cs';exe=root/'B9SymJet.exe'
    if not dst.exists() or dst.read_text()!=source:dst.write_text(source)
    if not exe.is_file() or exe.stat().st_mtime<dst.stat().st_mtime:
        cc=Path(os.environ['WINDIR'])/'Microsoft.NET/Framework64/v4.0.30319/csc.exe'
        subprocess.run([cc,'/nologo','/optimize+','/out:'+str(exe),str(dst)],cwd=root,env=environment(),check=True)
    return exe

def graphs(size):
    m=9;r=Random(99147);lookup={x:i for i,x in enumerate(edges(m))};out=[];seen=set()
    while len(out)<size:
        i,j=r.sample(range(m),2);k,l=r.sample(range(m),2)
        deg=[2]*m
        for _ in range(6):deg[r.randrange(m)]+=1
        rem=[deg[z]-int(z<5)-int(i==z)-int(j==z)-int(l==z) for z in range(m)]
        if min(rem)<0 or max(rem)>4:continue
        g=[]
        for left in range(4,0,-1):
            cand=[z for z in range(m) if 0<rem[z]<left];r.shuffle(cand)
            sel=[z for z in range(m) if rem[z]==left]
            if len(sel)>4 or len(sel)+len(cand)<4:break
            edge=tuple(sorted(sel+cand[:4-len(sel)]));g.append(lookup[edge])
            for z in edge:rem[z]-=1
        if any(rem):continue
        key=tuple(sorted(g)+[i,j,k,l])
        if key not in seen:out.append(key);seen.add(key)
    return out

def frame(seed):
    m=9;r=Random(seed)
    h=[[r.randrange(-37,38) for _ in range(4)] for i in range(8)]
    h.append([-sum(v) for v in zip(*h)]);c=[r.randrange(-37,38) for i in range(8)];c.append(-sum(c))
    HH=np.array(h);X=np.stack([(HH[:,i,None]*HH[:,j]-HH[:,j,None]*HH[:,i])%P for i,j in combinations(range(4),2)],axis=2)
    f=SimpleNamespace(b=root/f'B9-hard-sym-{seed}.bin')
    with f.b.open('wb') as stream:
        stream.write(struct.pack('<3i',9,6,126))
        for data in (dettab(h,4,m),dettab([tuple(x)+(v,) for x,v in zip(h,c)],5,m),X,np.array(edges(m))):
            stream.write(np.asarray(data,dtype='<i4').tobytes())
    return f
def main():
    m=9;q=5
    todo=[(1,(6,6,5,5),1),(1,(7,6,5,5),0),(1,(6,6,6,5),0),(0,(7,7,5,5),1),(0,(8,7,5,5),0),
          (0,(7,7,6,5),0),(0,(6,6,6,6),1),(0,(7,6,6,6),0)]
    vals=[count(m,k,q,highest=s)[a]['virtual'] for k,s,a in todo]
    middle=vals[0]-vals[1]-vals[2];end=vals[3]-vals[4]-vals[5]+vals[6]-vals[7]
    shear=positive((6,6,6,5,1),9,2)
    assert (middle,end,shear[1])==(445,113,15)
    size=int(sys.argv[1]) if len(sys.argv)>1 else 1200
    G=graphs(size);tag='B9-hard-sym-'+str(size);gp=save_graphs(G,tag);exe=symbinary();V=[];seeds=[]
    for j in range(16):
        s=45071+67*j;seeds.append(s);f=frame(s);cached=root/(tag+'-'+f.b.stem+'.bin');
        if cached.exists() and cached.stat().st_size==8+2*size*21:
            raw=cached.read_bytes();assert struct.unpack('<2i',raw[:8])==(size,21);val=np.frombuffer(raw[8:],dtype='<u2').reshape(size,21).astype(np.int64)
        else:val=Frame.run(f,exe,gp,tag)
        V.append(val)
        matrix=np.hstack(V);r,chosen=pivot(nm(matrix.T))
        print('hard outgoing rank',len(V),len(chosen),flush=True)
        assert len(chosen)<=end
        if len(chosen)==end:break
    assert len(chosen)==end
    r,cols=pivot(nm(matrix[chosen]));det=int(nm(matrix[chosen][:,cols]).det());assert det
    base=W/'B9-raw-9-2600-0.json';data=json.loads(base.read_bytes());assert data['hard_rank']==middle-end
    assert data['full_rank']-data['hard_rank']==shear[1]
    doc=dict(positive_characters=vals,hard_complex=[463,middle,end],hard_ranks=[middle-end,end],
        horizontal=463-(middle-end),shear_representation=[6,6,6,5,1],shear_koszul=shear[0],
        shear_rank=shear[1],complete_homogeneous_dimension=463-(middle-end)-shear[1],outgoing_det_mod1009=det,
        size=size,graphs=[G[i] for i in chosen],graph_pivots=chosen,evaluation_pivots=cols,seeds=seeds,
        inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),base,W/'B9RawJet.cs',W/'B9_positive_jet_space.py')})
    out=W/'B9-hard-jet-ceiling.json';out.write_text(json.dumps(doc,separators=(',',':'))+'\n')
    print('exact homogeneous dimension',doc['complete_homogeneous_dimension'],sha256(out.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':main()
