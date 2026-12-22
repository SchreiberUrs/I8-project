"""Hard, shear, cubic and physical functionals on the conserved three-form fibre."""
from B9_ten_basis import *
from B9_upper_firstjet import E as planes,U,vol
def tests(h,c,extra):
    J=Jet(h,[0]*10,0,[0]*4)
    free=sorted(J.vindex,key=J.vindex.get);d=len(free);aba=list(combinations(range(d),3));idx={t:i for i,t in enumerate(aba)}
    wr=np.zeros((6,d),dtype=np.int64);raw=[J.raw[i] for i in free]
    for n,(a,b) in enumerate(planes):
        for j,(i,u) in enumerate(raw):wr[n,j]=-int(vol(h[i],U[a],U[b],U[u]))
    R,pc=pivot(nm(wr));rot=np.array(R.tolist(),dtype=np.int64);assert len(pc)==6
    out=[];cuts={}
    for a,p in enumerate(pc):
        other=[j for j in range(d) if j not in pc[:a+1]]
        for i,j in combinations(other,2):
            s={}
            for k,x in enumerate(rot[a]):
                if x and k not in (i,j):
                    s[idx[tuple(sorted((k,i,j)))]]=int(x)*(-1)**(int(k>i)+int(k>j))
            out.append(s)
    assert len(out)==1460;cuts['hard']=len(out)
    residual=[j for j in range(d) if j not in pc]
    for u in U:
        gram=[(a,b,int(vol(h[i],u,U[x],U[y]))) for (a,(i,x)),(b,(j,y)) in combinations(enumerate(raw),2) if i==j]
        for o in residual:
            out.append({idx[tuple(sorted((a,b,o)))]:v*(-1)**(int(a>o)+int(b>o)) for a,b,v in gram if v and o not in (a,b)})
    cuts['shear']=len(out)
    out.append({idx[a,b,c0]:int(vol(h[i],U[x],U[y],U[z])) for (a,(i,x)),(b,(j,y)),(c0,(k,z)) in combinations(enumerate(raw),3) if i==j==k})
    cuts['cubic']=len(out)
    sig=[[asmod(J.sig[t,j]) for t in range(4)] for j in range(len(J.raw))]
    pairs=list(combinations(range(4),2))
    two=[[tuple((u[a]*v[b]-u[b]*v[a])%P for a,b in pairs) for v in sig] for u in sig]
    @cache
    def four(t):
        a,b,c,d=t;x=two[a][b];y=two[c][d]
        return (x[0]*y[5]-x[1]*y[4]+x[2]*y[3]+x[3]*y[2]-x[4]*y[1]+x[5]*y[0])%P
    @cache
    def seven(t):
        v=[]
        for i,j,k in combinations(range(7),3):
            a,b,c=[J.vindex.get(t[q]) for q in (i,j,k)]
            if a is None or b is None or c is None:continue
            e=four(tuple(t[q] for q in range(7) if q not in (i,j,k)))
            if e:v.append((idx[a,b,c],(-1)**(i+j+k-3)*e))
        return v
    @cache
    def leg(i,k,a):
        return [(t,asmod(v)) for t,(v,_) in J.leg(i,k,a,Z).items() if v]
    for case in extra:
        pp=[((),1)]
        for i,(k,a,_) in enumerate(case):
            vals=leg(i,k,a)
            if vals==[((),1)]:continue
            pp=[(s+t,v*w%P) for s,v in pp for t,w in vals if len(s)+len(t)<=7]
        ans={}
        for t,w in pp:
            if len(t)==7:
                for j,x in seven(t):ans[j]=(ans.get(j,0)+w*x)%P
        out.append(ans)
    cuts['physical']=len(out)
    return cuts,out
def applyrows(V,obs):
    # Each signed product is an integer, and abs(sum) <= 2600*504*1008 < 2^31.
    # Only nonzero entries are visited in native code.
    from uuid import uuid4
    tag=uuid4().hex;f=root/('B9-sparse-'+tag+'.in');fo=root/('B9-sparse-'+tag+'.out')
    with f.open('wb') as st:
        st.write(struct.pack('<3i',len(V),V.shape[1],len(obs)));st.write(np.asarray(V,dtype='<u2').tobytes())
        for row in obs:
            z=[(j,((x+P//2)%P)-P//2) for j,x in row.items() if x%P];st.write(struct.pack('<i',len(z)));st.write(np.asarray(z,dtype='<i4').tobytes())
    src=W/'B9SparseEval.cs';exe=root/'B9SparseEval.exe'
    if not exe.is_file() or exe.stat().st_mtime<src.stat().st_mtime:
        cc=Path(os.environ['WINDIR'])/'Microsoft.NET/Framework64/v4.0.30319/csc.exe'
        subprocess.run([cc,'/nologo','/optimize+','/out:'+str(exe),str(src)],cwd=root,env=environment(),check=True)
    subprocess.run([exe,f,fo],cwd=root,env=environment(),check=True)
    v=np.frombuffer(fo.read_bytes(),dtype='<u2').reshape(len(V),len(obs))
    return v
def obs_cases(seed,label):
    n={53:176,71:160}.get(seed,0) if label==0 else 0
    h,c=spec(seed,label)
    raw=profiles(h,c,n,3000+seed+13*label) if n else []
    return raw
def evaluate_seed(seed,label=0):
    base=json.loads((W/'B9-ten-complete-basis.json').read_bytes());g=base['graphs'];h,c=spec(seed,label)
    if seed in (53,71) and label==0:
        tag=base['tags'][int(seed==71)];V=readraw(tag)[base['rows']]
    elif (root/f'B9-basis10-7600-{seed}-L{label}-out.bin').is_file():V=readraw(f'B9-basis10-7600-{seed}-L{label}')[base['rows']]
    else:V=native(h,c,g,f'B9-ten-selected-{seed}-{label}-'+str(len(g)))
    cuts,rows=tests(h,c,obs_cases(seed,label));A=applyrows(V,rows)
    dest=W/f'B9-ten-tests-{seed}-{label}.npz';np.savez_compressed(dest,tests=A,ends=list(cuts.values()))
    print(seed,label,A.shape,cuts,sha256(dest.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':evaluate_seed(*map(int,sys.argv[1:]))

